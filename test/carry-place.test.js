// What a carry can't do in no time: move what is stored from one place to another (src/carry.js rule 2). Levels, φ and a driven
// terminal's voltage can jump; the amount in each place can't. One state carried two ways, which have to agree: at its held
// voltage and at its held current, as two spellings of one device, with an ion that barely moves and one that can't.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { perovskiteCell, ohmic, semiconductor, metal, tabulate, live, half, aqueous, bath } from '../src/kit.js';

const ok = (r, what = '') => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol, `${what}: ${a} against ${b} (allowed ${tol})`);
// the largest change of an ion's concentration at a node, of itself (where the two have the same nodes)
function moved(a, b, names = Object.keys(a.c)) {
  let worst = 0;
  for (const n of names) a.c[n].forEach((v, k) => { if (Number.isFinite(v) && v > 0) worst = Math.max(worst, Math.abs(b.c[n][k] / v - 1)); });
  return worst;
}
const T = 300, RT = GAS_CONSTANT * T, VT = RT / FARADAY, P = 'MAPbI₃', E = 'TiO₂', H = 'spiro-OMeTAD';
const fast = { promise: false };

// the kit's perovskite cell, lit, opened for 10 ms: vacancies of D 1e-17 m²/s, which go 1e-11 m in 10 µs
let cell = null;
function perovskite() {
  if (!cell) {
    const dev = compile(perovskiteCell({ V: 0 })), open = ok(dev.advance({ from: ok(dev.solve()), by: 0.01, I: { right: 0 }, ...fast }));
    const held = ok(dev.advance({ from: open, by: 1e-9, V: { right: open.terminals.right.V }, ...fast }));
    const behind = ok(dev.advance({ from: open, by: 1e-9, V: { right: open.terminals.right.V }, R: { right: 0.1 }, ...fast }));
    cell = { dev, frames: [['open', open], ['held at that voltage', held], ['behind R', behind]] };
  }
  return cell;
}
const EDITS = {
  'TiO₂ doped ×10': (d) => ({ [`regions/${E}/fixedCharge`]: 10 * d.definition.regions[0].fixedCharge }),
  'ε 24 → 60': () => ({ [`materials/${P}/epsr`]: 60 }),
  'a dipole at the face': () => ({ [`interfaces/${E}|${P}/dipole`]: -0.1 }),
  'a band edge': (d) => ({ [`materials/${E}/species/e-/mu0`]: d.definition.materials[E].species['e-'].mu0 + 5000 }),
};

test('one frame, one edit, at its held voltage, its held current and behind a resistance: the slow ions stay where they are, and the cell opened after reads one voltage', () => {
  const { dev, frames } = perovskite();
  for (const [what, patch] of Object.entries(EDITS)) {
    const next = dev.edit(patch(dev)), V = [];
    for (const [how, s] of frames) {
      const c = ok(next.carry(s), `${what}, ${how}`);
      assert.ok(moved(s, c, ['V+']) < 1e-9, `${what}, ${how}: a box's vacancies by ${moved(s, c, ['V+'])} of themselves`);
      V.push(ok(next.advance({ from: c, by: 1e-5, I: { right: 0 }, ...fast }), `${what}, ${how}`).terminals.right.V);
    }
    for (const v of V) near(v, V[0], 1e-4, `${what}: V_oc 10 µs on, by the three wires ${V}`);
  }
});

test('an ion that barely moves is carried as one that can\'t: the vacancies at D 1.0e-17, 1e-40 and 0', () => {
  const { dev, frames } = perovskite(), V = [1.0e-17, 1e-40, 0].map((D) => {
    const next = dev.edit({ ...EDITS['ε 24 → 60'](dev), [`materials/${P}/species/V+/D`]: D }), c = ok(next.carry(frames[0][1]), `D ${D}`);
    return ok(next.advance({ from: c, by: 1e-5, ...fast }), `D ${D}`).terminals.right.V;
  });
  near(V[1], V[2], 1e-7, 'D 1e-40 and 0'); near(V[0], V[2], 1e-4, 'D 1e-17 and 0');
});

test('a slow dopant in silicon: one half\'s donors ×10 move none of it, at either wire', () => {
  const si = semiconductor('Si');
  si.species.push({ name: 'I+', z: 1 }); si.materials.Si.species['I+'] = { D: 1e-18, cRef: 1, mu0: 0 };
  const N = units.perCm3(1e16), region = (name) => ({ name, material: 'Si', length: 1e-6, donors: N, c0: { 'I+': N / 10 } });
  const dev = compile({ T, library: [si], regions: [region('a'), region('b')], contacts: { left: ohmic({ V: 0, phi: 'uncharged' }), right: ohmic({ V: 0, phi: 'uncharged' }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 2e-9, hmax: 4e-8 } });
  const at = ok(dev.solve()), next = dev.edit({ 'regions/b/donors': 10 * N });
  for (const [how, s] of [['held at V', at], ['open', ok(dev.solve({ from: at, I: { right: 0 } }))]]) {
    const c = ok(next.carry(s), how);
    assert.ok(moved(s, c, ['I+']) < 1e-9, `${how}: ${moved(s, c, ['I+'])}`);
    near(ok(next.advance({ from: c, by: 1e-6, ...fast }), how).terminals.right.V, 0, 1e-4, `${how}: V, the same ohmic contact on both ends`);
  }
});

const ion = (D = 1e-9, mu0 = 0) => ({ D, cRef: 10, mu0 }), plate = (V = 0) => ({ capacitance: { C: 0.1, zeroCharge: 0 }, V });
test('two spellings of one device carry as one: a face\'s dipole d, and μ° shifted by −zFd past it', () => {
  // a salt film beside a bare insulator
  const film = compile({ T, species: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }], materials: { i: { epsr: 4, species: {} }, w: { epsr: 78, species: { 'M+': ion(1e-16), 'X-': ion(1e-16) } } }, regions: [{ name: 'ins', material: 'i', length: 1e-8 }, { name: 'w', material: 'w', length: 1e-7, c0: { 'M+': 10, 'X-': 10 } }],
    interfaces: { 'ins|w': { dipole: 0 } }, contacts: { left: plate(), right: plate() }, grid: { hmin: 5e-10, hmax: 5e-9 } }), rest = ok(film.solve());
  for (const [how, s] of [['held at V', rest], ['open', ok(film.solve({ from: rest, I: { right: 0 } }))]]) for (const d of [0.02, -0.1]) {
    const c = ok(film.edit({ 'interfaces/ins|w/dipole': d }).carry(s), `${how}, ${d} V`);
    const twin = ok(film.edit({ 'materials/w/species/M+/mu0': -FARADAY * d, 'materials/w/species/X-/mu0': FARADAY * d }).carry(s), `${how}, ${d} V, by μ°`);
    for (const q of [c, twin]) assert.ok(moved(s, q) < 1e-9, `the film, ${how}, ${d} V: a box's ions by ${moved(s, q)}`);
    // (the one device but for what φ and the far plate's V are counted from)
    if (how === 'open') { near(c.terminals.right.V - twin.terminals.right.V, d, 1e-9, `${d} V: V`); c.phi.forEach((v, k) => near(v - twin.phi[k], c.x[k] < 1e-8 || k === c.x.indexOf(1e-8) ? 0 : d, 1e-9, `${d} V: φ at node ${k}`)); }
  }
  // the perovskite cell's vacancies
  const { dev, frames } = perovskite(), d = -0.1, M = dev.definition.materials, patch = {};
  for (const m of [P, H]) for (const [n, q] of Object.entries(M[m].species)) patch[`materials/${m}/species/${n}/mu0`] = q.mu0 + (n === 'e-' ? 1 : -1) * FARADAY * d;
  for (const [how, s] of frames) for (const next of [dev.edit({ [`interfaces/${E}|${P}/dipole`]: d }), dev.edit(patch)]) assert.ok(moved(s, ok(next.carry(s), how), ['V+']) < 1e-9, `the cell, ${how}`);
});

test('a contact\'s offset is the twin of its ion\'s μ°: moved by 0.1 V at open circuit, the voltage goes by −0.1 V and no ion does', () => {
  for (const left of ['plate', 'M']) for (const epsr of left === 'M' ? [78, 0] : [78]) {
    const M = (offset) => ({ terminal: 'M+', species: { 'M+': { type: 'equilibrium', offset } }, phi: 'uncharged', V: 0 });
    const dev = compile({ T, species: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }], materials: { w: { epsr, species: { 'M+': ion(), 'X-': ion() } } }, regions: [{ name: 'a', material: 'w', length: 1e-6, c0: { 'M+': 10, 'X-': 10 } }], contacts: { left: left === 'M' ? M(0) : plate(), right: M(0) }, grid: { hmin: epsr ? 2e-10 : 2e-8, hmax: 2e-8 } });
    const s = ok(dev.solve({ from: ok(dev.solve()), I: { right: 0 } })), c = ok(dev.edit({ 'contacts/right/species/M+': { type: 'equilibrium', offset: 0.1 } }).carry(s));
    near(c.terminals.right.V - s.terminals.right.V, -0.1, 1e-7, `${left}, ε ${epsr}: V`); assert.ok(moved(s, c) < 1e-7, `${left}, ε ${epsr}: ${moved(s, c)}`);
  }
});

test('a partition coefficient edited in mid-diffusion moves nothing through the face but between its own two cells, at either wire', () => {
  const L = 1e-4, sp = () => ({ 'M+': { D: 1e-9, cRef: 1, mu0: 0 }, 'X-': { D: 1e-9, cRef: 1, mu0: 0 }, N: { D: 1e-9, cRef: 1, mu0: 0 } });
  const dev = compile({ T, species: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }, { name: 'N', z: 0 }], materials: { w: { epsr: 78, species: sp() }, m: { epsr: 78, species: sp() } }, regions: [{ name: 'a', material: 'w', length: L, c0: { 'M+': 100, 'X-': 100, N: 10 } }, { name: 'b', material: 'm', length: L, c0: { 'M+': 10, 'X-': 10, N: 1 } }],
    interfaces: { 'a|b': { dipole: 0, species: { 'M+': 'equilibrium', 'X-': 'equilibrium', N: 'equilibrium' } } }, contacts: { left: plate(), right: plate() }, grid: { hmin: 1e-10, hmax: 5e-6, ratio: 1.3 } });
  const edits = { 'N ×10 in b': { 'materials/m/species/N/mu0': -RT * Math.log(10) }, 'the salt ×3 in b': { 'materials/m/species/M+/mu0': -RT * Math.log(3), 'materials/m/species/X-/mu0': -RT * Math.log(3) }, 'c_ref': { 'materials/m/species/N/cRef': 10 } };
  for (const I of [null, { right: 0 }]) {
    const s = ok(dev.advance({ by: 0.1, ...(I && { I }), ...fast })), f = s.x.findIndex((x, k) => k && x === s.x[k - 1]);
    for (const [what, patch] of Object.entries(edits)) {
      const c = ok(dev.edit(patch).carry(s), what);
      for (const n of Object.keys(s.c)) for (let k = 0; k < s.x.length; k++) if (k !== f && k !== f - 1) near(c.c[n][k] / s.c[n][k], 1, 1e-7, `${what}, ${I ? 'open' : 'held at V'}: ${n} at node ${k}`);
    }
  }
});

// three ions mixing between two plates
function junction(L) {
  const D = { 'H+': 9.3e-9, 'Na+': 1.33e-9, 'Cl-': 2.03e-9 }, f = (x) => 0.5 * (1 + Math.tanh((x - L / 2) / (L / 30))), mix = (a, b) => tabulate((x) => a + (b - a) * f(x), { x0: 0, x1: L, n: 400 });
  return compile({ T: 298.15, species: [{ name: 'H+', z: 1 }, { name: 'Na+', z: 1 }, { name: 'Cl-', z: -1 }], materials: { w: { epsr: 78, species: Object.fromEntries(Object.entries(D).map(([k, d]) => [k, { D: d, cRef: 1, mu0: 0 }])) } },
    regions: [{ name: 'a', material: 'w', length: L, c0: { 'H+': mix(100, 1), 'Na+': mix(1, 20), 'Cl-': mix(101, 21) } }], contacts: { left: plate(), right: plate() }, grid: { hmin: 1e-10, hmax: L / 60, ratio: 1.3 } });
}
test('three ions in mid-mixing, carried to other grids and lengths: φ spans what it did, at either wire, on 10 µm and 1 mm', () => {
  const span = (r) => Math.max(...r.phi) - Math.min(...r.phi);
  for (const L of [1e-5, 1e-3]) for (const I of [null, { right: 0 }]) {
    const dev = junction(L), s = ok(dev.advance({ by: (L * L) / 1e-6, ...(I && { I }), ...fast }));
    for (const [what, next] of Object.entries({ finer: dev.regrid({ hmin: 1e-10, hmax: L / 140, ratio: 1.2 }), coarser: dev.regrid({ hmin: 1e-10, hmax: L / 25, ratio: 1.4 }), 'a node more': dev.edit({ 'regions/a/length': 1.001 * L }), longer: dev.edit({ 'regions/a/length': 1.1 * L }) })) {
      const c = ok(next.carry(s), `${L} m, ${what}`);
      // (a tenth longer, with its charges where they were, the field of its layers goes a tenth further)
      near(span(c), span(s), what === 'longer' ? 6e-3 : 1e-3, `${L} m, ${I ? 'open' : 'held at V'}, ${what}: φ's span`);
    }
  }
});

// a neutral battery's cell between two metals, 200 A/m² for 2 s (demos/stack.html's)
const K0 = 100 / FARADAY, side = (E0, k0 = K0) => ({ phi: 'uncharged', reactions: [{ equation: 'Li+ + e- + Ox = Red', fixed: { Ox: 0, Red: -E0 * FARADAY }, k0 }] });
const battery = () => compile({ T: 298.15, library: [{ species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'PF6-', z: -1, cRef: 1000 }], materials: { el: { epsr: 0, species: { 'Li+': { D: 2.42e-10, mu0: 0 }, 'PF6-': { D: 3.95e-10, mu0: 0 } } } } }, metal('Cu', { material: 'copper' }), metal('Al', { material: 'aluminium' })],
  regions: [{ name: 'cu', material: 'copper', length: 2e-5 }, { name: 'el', material: 'el', length: 1e-4, c0: { 'Li+': 1000, 'PF6-': 1000 } }, { name: 'al', material: 'aluminium', length: 2e-5 }], interfaces: { 'cu|el': side(0.09), 'el|al': side(3.43) }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 3.34 }) }, grid: { hmin: 2e-7, hmax: 4e-6, ratio: 1.15 } });
test('the frame a carry returns agrees with itself: at an electrode that stores nothing, the current at the terminal, through the face, and the voltage they need', () => {
  const dev = battery(), rest = ok(dev.solve({ I: { right: 0 } })), on = ok(dev.advance({ from: rest, by: 2, I: { right: -200 }, ...fast })), off = ok(dev.advance({ from: on, by: 0.1, I: { right: 0 }, ...fast })), face = 'interfaces/el|al/reactions/0';
  for (const [how, s, I] of [['passing 200 A/m²', on, -200], ['relaxing, open', off, 0]]) for (const [what, patch] of Object.entries({ 'k₀ / 10': { [`${face}/k0`]: K0 / 10 }, 'E° + 0.1 V': { [`${face}/fixed/Red`]: -3.53 * FARADAY }, 'α 0.2': { [`${face}/alpha`]: 0.2 }, 'the metal, 0.1 S/m': { 'materials/aluminium/conductor/conductivity': 0.1 }, 'D of Li+ ×2': { 'materials/el/species/Li+/D': 4.84e-10 }, 'a longer film': { 'regions/el/length': 1.3e-4 } })) {
    const next = dev.edit(patch), c = ok(next.carry(s), `${how}, ${what}`), on1 = ok(next.advance({ from: c, by: 1e-9, ...fast }), `${how}, ${what}`);
    near(c.terminals.right.current, I, 1e-6, `${how}, ${what}: the terminal's current`);
    near(FARADAY * Math.abs(c.interfaces['el|al'].rates[0].total), Math.abs(I), 1e-4 + 1e-6 * Math.abs(I), `${how}, ${what}: the face's`);
    near(c.terminals.right.V, on1.terminals.right.V, 1e-6, `${how}, ${what}: V, and the next frame's`);
  }
});

test('thirty moves of a length slider on five ions in mid-charge, traces among them, and back: the voltage it had', () => {
  const L = 1e-5, z = { 'H+': 1, 'Na+': 1, 'Ca2+': 2, 'Cl-': -1, 'SO42-': -2 }, c0 = { 'H+': 1e-4, 'Na+': 100, 'Ca2+': 1e-4, 'Cl-': 100 - 1.7e-3, 'SO42-': 1e-3 }, D = { 'H+': 9.3e-9, 'Na+': 1.33e-9, 'Ca2+': 0.79e-9, 'Cl-': 2.03e-9, 'SO42-': 1.06e-9 };
  const dev = compile({ T, species: Object.entries(z).map(([name, q]) => ({ name, z: q })), materials: { w: { epsr: 78, species: Object.fromEntries(Object.entries(D).map(([n, d]) => [n, { D: d, cRef: 1, mu0: 0 }])) } }, regions: [{ name: 'a', material: 'w', length: L, c0 }], contacts: { left: plate(), right: plate() }, grid: { hmin: 2e-10, hmax: L / 40, ratio: 1.3 } });
  const s = ok(dev.advance({ from: ok(dev.solve()), by: 1e-6, I: { right: 1000 }, ...fast }));
  let at = s;
  for (let k = 1; k <= 30; k++) at = ok((k === 30 ? dev : dev.edit({ 'regions/a/length': L * (1 + 0.3 * Math.sin(k)) })).carry(at), `move ${k}`);
  near(at.terminals.right.V, s.terminals.right.V, 2e-4, 'V'); near(at.terminals.right.charge, s.terminals.right.charge, 1e-9 * Math.abs(s.terminals.right.charge), 'its charge');
});

// Fe³⁺/Fe²⁺ in strictly neutral salt water between two platinum plates, each with a double layer below the grid
function ironCell(salt = 10) {
  const pt = () => ({ conductor: { species: 'e-', conductivity: 9.5e6 } }), w = { D: 1e-9, mu0: 0 }, face = { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1, alpha: 0.5 }] };
  return compile({ T: 298.15, species: [['Fe3+', 3], ['Fe2+', 2], ['Na+', 1], ['Cl-', -1]].map(([name, q]) => ({ name, z: q, cRef: 1000 })).concat([{ name: 'e-', z: -1 }]), materials: { water: { epsr: 0, species: { 'Fe3+': w, 'Fe2+': w, 'Na+': w, 'Cl-': w } }, Pt: pt() },
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 1e-4, c0: { 'Fe3+': 1, 'Fe2+': 1, 'Na+': salt, 'Cl-': salt + 5 } }, { name: 'Pt2', material: 'Pt', length: 1e-6 }], interfaces: { 'Pt|water': face, 'water|Pt2': face }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) }, grid: { hmin: 1e-6, hmax: 2e-6, ratio: 1.1 } });
}
test('an electrode in strictly neutral water at a held current, regridded and lengthened: it can be advanced, at any salt', () => {
  for (const salt of [10, 100, 1000]) {
    const dev = ironCell(salt);
    const s = ok(dev.advance({ from: ok(dev.solve()), by: 1e-3, I: { left: 1 }, ...fast })), on = (d, c, what) => ok(d.advance({ from: c, by: 1e-3, ...fast }), what);
    const want = on(dev, s).terminals.left.V;
    for (const [how, next, tol] of [['finer', dev.regrid({ hmin: 5e-7, hmax: 1e-6, ratio: 1.1 }), 1e-4], ['longer', dev.edit({ 'regions/water/length': 1.05e-4 }), 2e-4]]) { const what = `${salt} mM, ${how}`, c = ok(next.carry(s), what); near(on(next, c, what).terminals.left.V, want, tol, `${what}: V 1 ms on`); }
  }
});

test('a page\'s slider on a lit cell at open circuit: 10 µs after the edit, the voltage of vacancies that haven\'t moved', async () => {
  const lv = live(perovskiteCell({ V: 0 }), { promise: false });
  try {
    await lv.ready; await lv.advance({ by: 0.01, I: { right: 0 } });
    await lv.edit({ [`materials/${P}/epsr`]: 60 });
    const { result } = await lv.advance({ by: 1e-5 });
    near(result.terminals.right.V, 0.4884, 2e-4, 'V_oc');
  } finally { lv.close(); }
});

test('a contact that passes its ion at a rate, on neutral water at a held current: the rate halved, the frame carried has the voltage it needs', () => {
  const cell = (G) => ({ T, species: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }], materials: { w: { epsr: 0, species: { 'M+': ion(), 'X-': ion() } } }, regions: [{ name: 'a', material: 'w', length: 1e-5, c0: { 'M+': 10, 'X-': 10 } }],
    contacts: { left: { terminal: 'M+', species: { 'M+': 'equilibrium' }, phi: 'uncharged', V: 0 }, right: { terminal: 'M+', species: { 'M+': { type: 'conductance', G } }, phi: 'uncharged', V: 0 } }, grid: { hmin: 2e-7, hmax: 5e-7 } });
  const G = 1e3, dev = compile(cell(G)), s = ok(dev.advance({ from: ok(dev.solve()), by: 1e-3, I: { right: 1 }, ...fast })), next = dev.edit({ 'contacts/right/species/M+': { type: 'conductance', G: G / 2 } });
  const c = ok(next.carry(s)), on = ok(next.advance({ from: c, by: 1e-9, ...fast }));
  assert.ok(Math.abs(c.terminals.right.V - s.terminals.right.V) > 5e-4, `${s.terminals.right.V} → ${c.terminals.right.V} V`);
  near(c.terminals.right.V, on.terminals.right.V, 1e-6, 'V, and the next frame\'s'); near(c.terminals.right.current, 1, 1e-6, 'the current');
});

test('a fixed charge edited beside sealed ions, which can\'t have moved to it: a field where one can be made, else refused, naming the charge', () => {
  const film = (epsr, L, ends) => compile({ T, species: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }], materials: { w: { epsr, species: { 'M+': ion(), 'X-': ion() } } }, regions: [{ name: 'a', material: 'w', length: L, c0: { 'M+': 100, 'X-': 100 } }], contacts: { left: ends(), right: ends() }, grid: { hmin: Math.min(2e-10, L / 50), hmax: L / 40 } });
  const patch = { 'regions/a/fixedCharge': -10 * FARADAY }, thin = film(78, 1e-8, plate), s = ok(thin.solve()), c = ok(thin.edit(patch).carry(s));
  // (uniform, between two plates at 0 V: ρL²/8ε at the middle, beside the plates' ρL/2C)
  const rho = -10 * FARADAY, want = (rho * 1e-16) / (8 * 78 * 8.8541878128e-12) + (rho * 1e-8) / (2 * 0.1), mid = c.x.findIndex((x) => x >= 5e-9);
  assert.ok(moved(s, c) < 1e-9, 'its ions where they were'); near(c.phi[mid], want, 2e-3 * Math.abs(want), 'φ in the middle');
  const thick = film(78, 1e-4, plate), r = thick.edit(patch).carry(ok(thick.solve()));
  assert.ok(!r.ok); assert.match(r.detail, /the edit changes the fixed charge of region 'a' by -9\.65e\+1 C\/m², and no ion has had time to move to it/);
  const water = ironCell(), q = water.edit({ 'regions/water/fixedCharge': -FARADAY }).carry(ok(water.solve()));
  assert.ok(!q.ok); assert.match(q.detail, /the edit charges the strictly neutral region 'water' \(ε = 0.*whose ions are sealed/);
});

test('silver in strictly neutral water at rest, its faces near their zero of charge: lengthened, more of the same solution and no voltage', () => {
  const silver = half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 }), face = { capacitance: { C: 0.2, zeroCharge: { E: 0, vs: { ...silver, at: { 'Ag+': 10 } } } }, diffuse: { epsr: 78.3 }, reactions: [{ ...silver, k0: 1e-2, alpha: 0.5 }] };
  const dev = compile({ T: 298.15, library: [aqueous(['Ag+', 'NO3-'], { epsr: 0 }), metal('Ag')], regions: [{ name: 'left', material: 'Ag', length: 2e-6 }, { name: 'cell', material: 'water', length: 20e-6, c0: { 'Ag+': 10, 'NO3-': 10 } }, { name: 'right', material: 'Ag', length: 2e-6 }],
    interfaces: { 'left|cell': face, 'cell|right': face }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0.2 }) }, grid: { hmin: 1e-8, hmax: 5e-7 } });
  const s = ok(dev.solve({ from: ok(dev.solve()), I: { right: 0 } }));
  for (const f of [1.0001, 1.1]) {
    const c = ok(dev.edit({ 'regions/cell/length': f * 20e-6 }).carry(s), `×${f}`);
    near(c.terminals.right.V, 0, 1e-12, 'V'); for (const n of ['Ag+', 'NO3-']) c.c[n].forEach((v) => { if (Number.isFinite(v)) near(v, 10, 1e-9, n); });
  }
});

// A film of acid with a metal through part of it, hydrogen adsorbed on the metal (bench/families.js's porous: goes-on found both). At 2.7.0 a nudge of the double layer's
// capacitance, or of the port's area, threw "Cannot read properties of undefined (reading 'name')"; and lengthening the film past the metal, which leaves the metal as it
// is, put the coverage in the metal's last cell from 0.446 to 0.838, or over 1 and refused, its amount grown as its cell's whole volume.
test('what sits on an electrode in a window of a film stays as it is through an edit of the film past it, and of its double layer', () => {
  const L = 3e-4, c = { 'Na+': 100, 'ClO4-': 101, 'H+': 1 }, sol = aqueous(Object.keys(c), { epsr: 0 });
  const film = (window) => compile({
    T: 298.15, library: [sol], species: [{ name: 'e-', z: -1 }], regions: [{ name: 'film', material: 'water', length: L, c0: c }],
    ports: { metal: { region: 'film', window, terminal: 'e-', V: 0, area: 1 / L, capacitance: { C: 0.2, zeroCharge: 0 }, surface: { Hads: { mu0: 0, capacity: 1e-5, theta0: 0.01 } }, reactions: [{ equation: 'H+ + e- = Hads', k0: 1e-4, alpha: 0.5 }] } },
    contacts: { right: bath(c, { reference: 'H+', V: 0 }) }, grid: { hmin: L / 100, hmax: L / 20 },
  });
  for (const window of [[0, L], [0, L / 3]]) for (const V of [0, -0.1, -0.2]) {
    const dev = film(window), s = dev.solve({ V: { metal: V } }), was = s.ports.metal.theta.Hads;
    assert.ok(s.ok, s.reason);
    for (const f of [1.001, 1.03, 1.1, 1.5, ...(window[1] < L ? [0.8] : [])]) {
      const r = dev.edit({ 'regions/film/length': f * L }).carry(s), now = r.ok ? r.ports.metal.theta.Hads : [];
      assert.ok(r.ok, `the film ${f} times as long at ${V} V: ${r.reason}`);
      for (const v of now) assert.ok(Math.abs(v / was[0] - 1) < 1e-6, `${f} times as long at ${V} V: coverage ${v} where it was ${was[0]} (${now.slice(-3)})`);
    }
    for (const edit of [{ 'ports/metal/capacitance/C': 0.24 }, { 'ports/metal/area': 1.1 / L }]) {
      const r = dev.edit(edit).carry(s);
      assert.ok(r.ok, `${Object.keys(edit)}: ${r.reason}`);
      assert.ok(r.warnings.every((w) => !/undefined|species \d/.test(w.message)), JSON.stringify(r.warnings));
    }
  }
});

// Iron held where its hydroxide covers it all but 1e-20 of its sites: the amount on it no longer says its level, and a carry that asked for it to an ulp had none. At 2.7.0
// a longer film or more electrode was refused, "Newton stalled at the level of surface species 'Fe(OH)2'".
test('a passivated electrode takes a longer film as it is, and more electrode with its film spread over it', () => {
  const L = 1e-4, c = { 'Na+': 100, 'Cl-': 100, 'OH-': 1e-3, 'Fe2+': 1e-3 };
  c['Cl-'] = c['Na+'] + 2 * c['Fe2+'] - c['OH-'];
  const sol = aqueous(['Na+', 'Cl-', 'OH-', 'Fe2+'], { epsr: 0 });
  for (const window of [[0, L], [0, L / 3], undefined]) for (const C of [0.2, undefined]) {
    const dev = compile({
      T: 298.15, library: [sol], species: [{ name: 'e-', z: -1 }], regions: [{ name: 'film', material: 'water', length: L, c0: c }],
      ports: { iron: { region: 'film', ...(window && { window }), terminal: 'e-', V: 0, area: 1 / L, ...(C && { capacitance: { C, zeroCharge: 0 } }), surface: { 'Fe(OH)2': { mu0: -490e3, capacity: 1e-5, theta0: 1e-4 } },
        reactions: [{ equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: 1e-6, alpha: 0.5, bare: true }, { equation: 'Fe(s) + 2 OH- = Fe(OH)2 + 2 e-', fixed: { 'Fe(s)': 0 }, k0: 1e-4, alpha: 0.5 }] } },
      contacts: { right: bath(c, { reference: 'Cl-', V: 0 }) }, grid: { hmin: L / 80, hmax: L / 20 },
    });
    const s = dev.solve(), bare = s.ports.iron.bare[0];
    assert.ok(s.ok && bare < 1e-20, `${s.reason ?? ''} bare ${bare}`);
    for (const f of [1.001, 1.1, 1.4]) { const r = dev.edit({ 'regions/film/length': f * L }).carry(s); assert.ok(r.ok, `${window}, C ${C}, ${f} times as long: ${r.reason}`); for (const v of r.ports.iron.theta['Fe(OH)2']) assert.ok(Math.abs(v - 1) < 1e-9, `${f} times as long: coverage ${v}`); }
    const more = dev.edit({ 'ports/iron/area': 1.25 / L }).carry(s);
    assert.ok(more.ok, more.reason);
    for (const v of more.ports.iron.theta['Fe(OH)2']) assert.ok(Math.abs(v - 0.8) < 1e-6, `on a quarter more electrode: coverage ${v}`);
    if (!C) continue; // (a metal laid bare at a volt, with no layer to charge, jumps: terminals.md, "Without a double layer")
    const on = dev.edit({ 'ports/iron/area': 1.25 / L }).advance({ from: more, by: 1e-9, promise: false });
    assert.ok(on.ok, `${window}, C ${C}: ${on.reason}`);
  }
});
