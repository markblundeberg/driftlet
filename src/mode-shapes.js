// A stability mode's shapes, and an impedance response's, in the result's own readouts (the facade's, src/api.js): a mode's right
// profile, what each readout does per unit of the mode's amplitude, and its left vector, the mode's
// amplitude per unit of each stored readout added, both by the names a result reads.
//
// modeShapes(model, mode) → { profile, left, unmapped }
//   profile: { phi (V), mu ({ species: J/mol }), c ({ species: mol/m³ }), each { re, im } per node as
//     r.phi, r.mu, r.c; terminals: { name: { V: { re, im } } } (0 where the terminal is held at a
//     voltage); interfaces: { 'A|B': { gates: { g }, theta: { species }, adsorbates: { plane:
//     { species: { theta } } }, diffuse: { side: { excess: { species } } } } }, electrodes:
//     { 'A|B': { charge } }, ports: { name: { gates: { g }, theta: { species } } } (a port's per
//     node of its window, as r.ports[name] reads them), each only where the device has one, each
//     leaf { re, im } }
//   left: { c, interfaces, electrodes, ports (the stored readouts of profile, the same paths), constrained }
//     or null; unmapped: the ids of storing rows no readout names (left is then null).
//
// Normalisation. stability.js normalises the right vector x to its largest φ̂ or level entry (1, in
// V_T or RT) and the left one y to yᵀMx = 1, M the storage: Σ over the stores of rows the pencil
// solves of y[row]·δamount. Each store is read out as one readout q = amount/d (c = amount/measure,
// θ = amount/sites, a gate's fraction its amount, an electrode's charge F·z·amount), so profile's leaf
// is δamount/d and left's y[row]·d: the sum over every stored leaf of left·profile is 1 exactly, and
// the sum of one mode's left against another's profile 0 (to the modes' resolution). A leaf whose row
// is held (a contact's box) reads left 0: no perturbation there reaches the pencil. A storing row
// that no readout names would break the sum: then left is null and unmapped names it, never a
// left that sums short. constrained (stability.js): a dual defined only on perturbations that hold
// the conserved amounts fixed (an unresolved zero beside a conserved direction).
//
// impedanceShapes(model, raw, driven, kind, charges) → profile: the same profile for impedance's
// response at one frequency (impedance.js, profiles: true), raw its slots scaled to one volt of the
// driven terminal's δV (behind a resistance, of its source's), with the drive's pins:
// terminals[name].V reads every held voltage's δV too (the driven one's exactly 1 + 0i, the others'
// 0, at AC ground), a current-held or resistance-driven terminal's its slot's, and each terminal's
// charge where it has one (a voltage-held one's from charges, the readback's). No left: a response
// has no dual.
import { FARADAY } from './constants.js';
import { addTerm } from './kernels/sum.js';
import { vector } from './kernels/arnoldi.js';

const cplx = () => ({ re: 0, im: 0 });

// A complex response of the layout's slots, (slots + lo), as r.phi, r.mu and r.c read a state, and
// each store's change of amount: slotReadouts(model, ws, slots, lo, pins) → { phi, mu, c, amounts }.
// pins: null where every terminal's drive is held (a stability mode), or { re, im } per terminal,
// the drive's own part of every input (the pencil's border: a held voltage's δV̂, a held current's
// δ(I/F)), as impedance's pencil reads it, so a held box's store and a hold's level move with it.
// φ and μ as r.phi and r.mu read them (readout.js solution): a face's own plane (beside a diffuse
// layer, an inner one) is no node's, a shared tie's removed side reads its kept one's (its offset a
// constant), and a held box its hold's level. (Read as a node's, the plane's φ beside the salt cell's
// layer was its edge's δφ: 77×.) Each store's change of amount (amounts.re[store.index]; NaN for a
// charge's, which has no row of its own): c is the node's own material store's, amount@g:i, as r.c
// reads it: a face's beside it (an analytic layer's excess, a conductor's surface charge, an
// adsorbate's) books on the same row but is no concentration (read as one, the salt cell's edge node
// read the layer's excess, −1e-8 for 9.97 mol/m³).
export function slotReadouts(model, ws, slots, lo, pins = null) {
  const L = model.layout, { species, grid } = model.spec;
  const phi = vector(grid.nNodes, true);
  const speciesArrays = () => Object.fromEntries(species.map(({ name }) => [name, vector(grid.nNodes, true)]));
  const mu = speciesArrays(), c = speciesArrays();
  for (const v of [phi, ...Object.values(mu), ...Object.values(c)]) { v.re.fill(NaN); v.im.fill(NaN); }
  const sum = new Float64Array(2);
  // (an input's drive part, [terminal, weight] pairs, on the pins: 0 where they are held)
  const driven = (drive, part) => { let v = 0; if (pins) for (const [t, w] of drive) v += w * pins[part][t]; return v; };
  const planes = new Set(L.faces.flatMap((fc) => fc.unknowns.filter((e) => (e.kind === 'phi' || e.kind === 'level') && e.tie === undefined).map((e) => e.slot)));
  const put = (kind, sp, node, re, im) => {
    // (a port's surface species, an index past the device's, has no profile here)
    const out = kind === 'phi' ? phi : sp < species.length ? mu[species[sp].name] : null;
    if (!out) return;
    const unit = kind === 'phi' ? model.VT : model.RT;
    out.re[node] = unit * re; out.im[node] = unit * im;
  };
  for (let r = 0; r < L.n; r++) {
    if (planes.has(r) || (L.kind[r] !== 'phi' && L.kind[r] !== 'level')) continue;
    put(L.kind[r], L.species[r], L.node[r], slots.re[r] + lo.re[r], slots.im[r] + lo.im[r]);
  }
  for (const fc of L.faces) for (const e of fc.unknowns) {
    if (e.tie !== 'shared' || e.aliasNode === null) continue;
    put(e.kind, e.species, e.aliasNode, slots.re[e.slot] + lo.re[e.slot], slots.im[e.slot] + lo.im[e.slot]);
  }
  for (const h of L.holds) {
    if (h.neutral) continue;
    const rb = L.readbacks[h.readback], f = h.level.form;
    let re = driven(h.level.drive, 're'), im = driven(h.level.drive, 'im');
    for (let j = 0; j < f.slots.length; j++) { re += f.weights[j] * (slots.re[f.slots[j]] + lo.re[f.slots[j]]); im += f.weights[j] * (slots.im[f.slots[j]] + lo.im[f.slots[j]]); }
    put(h.kind, rb.species, rb.node, re, im);
  }
  const amounts = vector(L.stores.length, true);
  amounts.re.fill(NaN); amounts.im.fill(NaN);
  for (const store of L.stores) {
    if (store.row < 0) continue;
    for (const part of ['re', 'im']) {
      sum[0] = sum[1] = 0;
      for (let k = 0; k < store.inputs.length; k++) {
        const { form: f, drive } = store.inputs[k], slope = ws.slopes[store.offset + k];
        for (let j = 0; j < f.slots.length; j++) {
          const r = f.slots[j];
          addTerm(sum, f.weights[j] * slope, slots[part][r], lo[part][r]);
        }
        if (pins && drive.length) addTerm(sum, slope, driven(drive, part), 0);
      }
      amounts[part][store.index] = sum[0] + sum[1];
    }
    // (a state's store, a gate's, profiles no species; nor does a port's surface species, past the device's)
    if (store.of !== 'species' || !(store.species < species.length) || store.isotherm || !(store.measure > 0) || !/^amount@\d+:\d+$/.test(store.id)) continue;
    const out = c[species[store.species].name];
    out.re[store.box] = amounts.re[store.index] / store.measure; out.im[store.box] = amounts.im[store.index] / store.measure;
  }
  return { phi, mu, c, amounts };
}

export function impedanceShapes(model, raw, driven, kind, charges) {
  const { profile } = modeShapes(model, { profile: raw, left: null });
  model.terminals.forEach((t, k) => {
    if (model.layout.terminalSlot[k] >= 0) return;
    profile.terminals[t.name].V = { re: model.VT * raw.pins.re[k], im: model.VT * raw.pins.im[k] };
    if (charges[k]) profile.terminals[t.name].charge = charges[k];
  });
  // (the unit itself: held at a voltage or a current, the driven terminal's δV; behind a resistance
  // the unit is its source's, and its own δV, 1 − R·Y, is its slot's, read above)
  if (kind !== 'R') profile.terminals[model.terminals[driven].name].V = { re: 1, im: 0 };
  return profile;
}
const vec = (n, fill) => ({ re: new Float64Array(n).fill(fill), im: new Float64Array(n).fill(fill) });

export function modeShapes(model, mode) {
  const L = model.layout, spec = model.spec, { species } = spec, nn = spec.grid.nNodes, n = L.n;
  const raw = mode.profile, y = mode.left, amounts = raw.amounts;
  const faceName = (f) => spec.faces[f].name;
  const portOf = (name) => spec.ports.find((p) => p.name === name);
  const profile = { phi: raw.phi, mu: raw.mu, c: raw.c, terminals: {}, interfaces: {}, electrodes: {}, ports: {} };
  const left = { c: Object.fromEntries(species.map(({ name }) => [name, vec(nn, NaN)])), terminals: {}, interfaces: {}, electrodes: {}, ports: {}, constrained: !!y?.constrained };
  model.terminals.forEach((t, k) => {
    const s = L.terminalSlot[k];
    profile.terminals[t.name] = { V: s >= 0 ? { re: model.VT * (raw.slots.re[s] + raw.lo.re[s]), im: model.VT * (raw.slots.im[s] + raw.lo.im[s]) } : cplx() };
  });
  // (a leaf: profile's at path from δamount/d, left's y[row]·d; a node-indexed one at index k of an array of length len)
  const at = (root, path, k, len) => {
    let o = root;
    for (const p of path.slice(0, -1)) o = (o[p] ??= {});
    const last = path.at(-1);
    if (k === undefined) return (o[last] ??= cplx());
    o[last] ??= vec(len, NaN);
    return o[last];
  };
  const set = (leaf, k, re, im) => { if (k === undefined) { leaf.re = re; leaf.im = im; } else { leaf.re[k] = re; leaf.im[k] = im; } };
  // a terminal held at its current: its V an unknown, its row the current, which stores its charge Q
  // (its plate's, its boxes' Gauss readbacks), its held boxes' supplies (each amount by its gauge z)
  // and any balance rows a record folded into it, each by its weight (layout.js). Q is read as the
  // terminal's charge, F·δQ (C/m², as r.terminals[name].charge), left y[row]/F; a supply's or a fold's
  // share of the row goes to its store's own leaf, y[row]·weight·d (a held contact box's c then has
  // a left of its own). δQ is the row's storage Mx (stability.js profile.storage) less those shares.
  const held = [];
  model.terminals.forEach((t, k) => {
    const s = L.terminalSlot[k];
    if (s >= 0) held.push({ k, name: t.name, s, folded: new Map(L.terminalFold?.[k] ?? []), q: [raw.storage.re[s], raw.storage.im[s]] });
  });
  const weightIn = (h, st) => (st.row >= n ? (L.readbacks[st.row - n].kind === 'supply' && L.readbacks[st.row - n].terminal === h.k ? L.readbacks[st.row - n].gauge : 0) : (h.folded.get(st.row) ?? 0));
  const unmapped = [];
  for (const st of L.stores) {
    if (st.row < 0) continue;
    for (const h of held) { const w = weightIn(h, st); h.q[0] -= w * amounts.re[st.index]; h.q[1] -= w * amounts.im[st.index]; }
    let m, path, d, k, len;
    if (/^amount@\d+:\d+$/.test(st.id) && st.of === 'species' && st.species < species.length && !st.isotherm && st.measure > 0) {
      path = ['c', species[st.species].name]; d = st.measure; k = st.box; len = nn;
    } else if ((m = /^diffuse@(\d+):(left|right):(\d+)$/.exec(st.id))) {
      path = ['interfaces', faceName(+m[1]), 'diffuse', m[2], 'excess', species[+m[3]].name]; d = st.measure;
    } else if ((m = /^surface@(\d+)$/.exec(st.id))) {
      path = ['electrodes', faceName(+m[1]), 'charge']; d = 1 / (FARADAY * st.charge);
    } else if ((m = /^gate@(\d+):(\d+)$/.exec(st.id))) {
      path = ['interfaces', faceName(+m[1]), 'gates', spec.faces[+m[1]].gates[+m[2]].name]; d = 1;
    } else if ((m = /^fcov@(\d+):(\d+)$/.exec(st.id))) {
      path = ['interfaces', faceName(+m[1]), 'theta', spec.faces[+m[1]].surface[+m[2]].name]; d = st.params[0] * st.params[4];
    } else if ((m = /^ads@(\d+):(left|right)$/.exec(st.id))) {
      const e = L.faces[+m[1]].unknowns.find((u) => u.slot === st.row);
      path = ['interfaces', faceName(+m[1]), 'adsorbates', e.planes[0], species[st.species].name, 'theta']; d = st.params[0];
    } else if ((m = /^pgate@(.+):(\d+):(\d+)$/.exec(st.id))) {
      const p = portOf(m[1]);
      path = ['ports', p.name, 'gates', p.gates[+m[2]].name]; d = 1; k = p.nodes.findIndex(({ g }) => g === +m[3]); len = p.nodes.length;
    } else if ((m = /^pcov@(.+):(\d+):(\d+)$/.exec(st.id))) {
      const p = portOf(m[1]);
      path = ['ports', p.name, 'theta', p.surface[+m[2]].name]; d = st.measure * p.surface[+m[2]].capacity; k = p.nodes.findIndex(({ g }) => g === +m[3]); len = p.nodes.length;
    } else {
      // (a store the pencil pairs, on a row of its own or a terminal's, that no readout names)
      if (st.row < n || held.some((h) => weightIn(h, st) !== 0)) unmapped.push(st.id);
      continue;
    }
    const a = amounts.re[st.index], ai = amounts.im[st.index];
    if (path[0] !== 'c') set(at(profile, path, k, len), k, a / d, ai / d);
    if (!y) continue;
    let yr = st.row < n ? y.re[st.row] + y.lo.re[st.row] : 0, yi = st.row < n ? y.im[st.row] + y.lo.im[st.row] : 0;
    for (const h of held) { const w = weightIn(h, st); yr += w * (y.re[h.s] + y.lo.re[h.s]); yi += w * (y.im[h.s] + y.lo.im[h.s]); }
    set(at(left, path, k, len), k, yr * d, yi * d);
  }
  for (const h of held) {
    profile.terminals[h.name].charge = { re: FARADAY * h.q[0], im: FARADAY * h.q[1] };
    if (y) left.terminals[h.name] = { charge: { re: (y.re[h.s] + y.lo.re[h.s]) / FARADAY, im: (y.im[h.s] + y.lo.im[h.s]) / FARADAY } };
  }
  return { profile, left: y && !unmapped.length ? left : null, unmapped };
}

// the warning where a mode's left is null (stability.left): a store no readout names, or a left no double holds
export function leftMissing(unmapped, nulls) {
  const detail = unmapped.length ? `every mode's left is null: the device stores on rows no readout names (${unmapped.join(', ')}), so a left in the readouts would pair with its profile short of 1`
    : nulls ? `${nulls} mode${nulls > 1 ? 's have' : ' has'} a null left: normalised against its profile (left·profile = 1), it isn't representable in doubles` : null;
  return detail && { code: 'stability.left', note: true, message: 'The verdict and the modes stand. Only what each mode answers to (its left shape) could not be given.', fix: 'Nothing to change, unless you read mode.left, which is null here.', detail };
}
