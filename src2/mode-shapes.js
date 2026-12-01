// A stability mode's shapes in the result's own readouts (the facade's, src2/api.js): its right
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
import { FARADAY } from './constants.js';

const cplx = () => ({ re: 0, im: 0 });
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
