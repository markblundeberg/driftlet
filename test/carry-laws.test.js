// What a carry keeps, read by the public numbers alone (src/carry.js rules 2, 2b and 3): each conserved law's total, the
// ions in the profiles, in a contact's box and on a plate together, before and after a regrid or an edit, at a
// voltage, at open circuit, while a current charges the cell and behind a resistance. Where a terminal is driven it is that
// whole that stands still, not the free ions nor the charge alone: a contact's box holds what its voltage and the new
// device's laws give it, so the stretch it feeds takes up the difference. (test/carry-whole.test.js has what a state can
// get wrong with every total kept.)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { ownerOf } from '../src/api.js';
import { families, rng, hash } from '../bench/families.js';
import { live, check } from '../src/kit.js';
import { nodeWorker } from './worker-fixtures.js';
import { saltCell, NACL, RT as RT_DIFFUSE } from './diffuse-fixtures.js';

const T = 300, RT = GAS_CONSTANT * T, VT = RT / FARADAY;
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol * Math.abs(b), `${what}: ${a} against ${b} (${(a / b - 1).toExponential(2)}, allowed ${tol})`);
const ok = (r, what = '') => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
// ∫c dV of each species over the electrolyte, from the profiles: each node's value over half the cells beside it, in
// its own region (a shell's volume in a ball of inner radius r0)
function amounts(r, r0) {
  const { definition: def } = ownerOf(r).device, x = r.x, n = x.length, out = {};
  let region = 0;
  const shell = (a, b) => (r0 === undefined ? b - a : (4 / 3) * Math.PI * ((r0 + b) * (r0 + b) * (r0 + b) - (r0 + a) * (r0 + a) * (r0 + a)));
  for (let k = 0; k < n; k++) {
    const first = k === 0 || x[k] === x[k - 1], last = k === n - 1 || x[k] === x[k + 1];
    if (first && k > 0) region++;
    if (def.materials[def.regions[region].material].conductor) continue;
    const v = shell(first ? x[k] : (x[k - 1] + x[k]) / 2, last ? x[k] : (x[k] + x[k + 1]) / 2);
    for (const [name, c] of Object.entries(r.c)) if (Number.isFinite(c[k])) out[name] = (out[name] ?? 0) + c[k] * v;
  }
  return out;
}

// A salt film, its right contact passing the cation alone (or a pinned plate's), its left the anion alone or a
// blocking plate; the last few nodes under a barrier or in a well; the cation monovalent or divalent, free or bound to
// sites that can't move.
const L = 4e-8, R0 = 4e-8, ion = (D) => ({ D, cRef: 10, mu0: 0 });
function film({ left, right, epsr = 78, end, z, ball, bound }) {
  const M = z === 1 ? 'M+' : 'M2+', h = end === 'barrier' ? 2e4 : -8e3, hill = { mu0: { x: [0, 0.94 * L, 0.98 * L, L], values: [0, 0, h, h] } };
  return { M, def: {
    T, species: [{ name: M, z }, { name: 'X-', z: -1 }, ...(bound ? [{ name: 'S', z: 0 }, { name: 'MS', z }] : [])],
    materials: { w: { epsr, species: { [M]: ion(1e-9), 'X-': ion(1e-9), ...(bound && { S: ion(0), MS: ion(0) }) } } },
    regions: [{ name: 'el', material: 'w', length: L, c0: { [M]: 10, 'X-': 10 * z * (bound ? 1.2 : 1), ...(bound && { S: 2, MS: 2 }) }, ...(end !== 'flat' && { grade: { species: { [M]: hill, 'X-': hill } } }) }],
    ...(ball && { geometry: { type: 'spherical', r0: R0 } }), ...(bound && { bulkReactions: [{ equation: `${M} + S = MS`, kf: { w: 1e6 } }] }),
    contacts: { left: left === 'plate' ? { capacitance: { C: 0.05, zeroCharge: 0 }, V: 0 } : { terminal: 'X-', species: { 'X-': 'equilibrium' }, phi: 'uncharged', V: 0 },
      right: { terminal: M, species: { [M]: 'equilibrium' }, phi: right === 'pinned' ? { type: 'pinned', zeroCharge: 0 } : 'uncharged', V: 0 } },
    grid: { hmin: 5e-10, hmax: 2e-9 },
  } };
}

test('a driven contact: free ions, ions in its box and charge on its plate together, unchanged by every regrid and edit but for what a length brings, none refused', () => {
  let judged = 0, worst = { off: 0 };
  for (const left of ['anion', 'plate']) for (const right of ['uncharged', 'pinned']) for (const end of ['flat', 'barrier', 'well']) for (const [z, ball, bound] of [[1, false, false], [2, false, true], [1, true, true], [2, true, false]]) for (const epsr of left === 'plate' || right === 'pinned' ? [78] : [78, 0]) {
    const { M, def } = film({ left, right, epsr, end, z, ball, bound }), dev = compile(def), at = ok(dev.solve({ V: { right: 0.01 } })), r0 = ball ? R0 : undefined;
    const law = (r) => { const a = amounts(r, r0); return { ion: a[M] + (a.MS ?? 0) + r.terminals.right.charge / (z * FARADAY), ...(bound && { sites: a.S + a.MS }), ...(left === 'plate' && { 'X-': a['X-'] }) }; };
    const ways = { finer: () => dev.regrid({ hmin: 2e-10, hmax: 1e-9 }), coarser: () => dev.regrid({ minCells: 8 }), longer: () => dev.edit({ 'regions/el/length': 1.7 * L }), shorter: () => dev.edit({ 'regions/el/length': 0.6 * L }), up: () => dev.edit({ [`materials/w/species/${M}/mu0`]: 4000 }), down: () => dev.edit({ [`materials/w/species/${M}/mu0`]: -4000 }) };
    const open = ok(dev.solve({ from: at, I: { right: 0 } }));
    for (const [how, r] of [['open', open], ['charging', ok(dev.advance({ from: at, by: 1e-7, I: { right: ball ? 1e-12 : 50 }, promise: false }))], ['behind R', ok(dev.advance({ from: open, by: 1e-8, V: { right: 0.02 }, R: { right: ball ? 1e12 : 1e-3 }, promise: false }))]]) for (const [way, make] of Object.entries(ways)) {
      const what = `${left}, ${right}, ε ${epsr}, ${end}, z ${z}${ball ? ', ball' : ''}${bound ? ', bound' : ''}, ${how}, ${way}`, c = ok(make().carry(r), what), before = law(r), after = law(c), size = amounts(r, r0)[M];
      // (in a ball each shell grows by its own share, so a bath's anions there bring theirs by where they are, 1e-6 off their mean)
      // (a longer film brings more of what it is made of, and no charge: its sites and its sealed salt at their concentrations, the cation
      // as many as the anions it comes with, whatever the contact's plate holds)
      const f = { longer: 1.7, shorter: 0.6 }[way];
      if (f) { const v = (x) => (ball ? (R0 + x * L) * (R0 + x * L) * (R0 + x * L) - R0 * R0 * R0 : x), more = v(f) / v(1) - 1, X = amounts(r, r0)['X-']; before.ion += (more * X) / z; for (const k of ['sites', 'X-']) if (k in before) before[k] *= 1 + more; }
      judged++;
      assert.ok(!c.warnings.some((w) => w.amounts), `${what}: no amount said to have moved`);
      for (const k of Object.keys(before)) { const off = Math.abs(after[k] - before[k]) / Math.max(size, Math.abs(before[k])); if (off > worst.off) worst = { off, what: `${what}: ${k}` }; assert.ok(off <= (f && ball && left === 'anion' ? 1e-5 : 1e-11), `${what}: ${k} ${before[k]} → ${after[k]} (${off.toExponential(2)})`); }
    }
  }
  assert.ok(judged >= 900, `${judged} judged; worst ${JSON.stringify(worst)}`);
});

// Contacts that pass one ion each, at open circuit: the film's ions can't leave, and where nothing flows and its ends
// carry no charge it is one Boltzmann profile, so V = 2V_T·ln(c/c_before) + Δμ°/F for the bulk concentration c.
const selective = (grid, grade) => ({
  T, species: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }], materials: { w: { epsr: 78, species: { 'M+': ion(1e-9), 'X-': ion(1e-9) } } },
  regions: [{ name: 'el', material: 'w', length: 2e-8, c0: { 'M+': 10, 'X-': 10 }, ...(grade && { grade: { species: { 'M+': { mu0: grade }, 'X-': { mu0: grade } } } }) }],
  contacts: { left: { terminal: 'X-', species: { 'X-': 'equilibrium' }, phi: 'uncharged', V: 0 }, right: { terminal: 'M+', species: { 'M+': 'equilibrium' }, phi: 'uncharged', V: 0 } }, grid,
});
test('at open circuit a carry lands on the voltage its ions set: through a barrier only the last node samples, a length, a change of μ°', () => {
  const opened = (dev) => ok(dev.solve({ from: ok(dev.solve()), I: { right: 0 } }));
  // (40 cells to 8: the half cell under the barrier is empty, so the bulk's 39.5 of 40 parts hold what 7.5 of 8 then do)
  const fine = compile(selective({ minCells: 40 }, { x: [0, 0.975 * 2e-8, 0.99 * 2e-8, 2e-8], values: [0, 0, 1e5, 1e5] })), coarse = fine.regrid({ minCells: 8 }), r = opened(fine), c = ok(coarse.carry(r)), s = ok(coarse.solve({ from: c }));
  const V = 2 * VT * Math.log(79 / 80 / (15 / 16));
  for (const [what, q] of [['carried', c], ['solved', s]]) { near(q.terminals.right.V, V, 1e-9, `${what}: V`); near(amounts(q)['M+'], amounts(r)['M+'], 1e-12, `${what}: M+`); }
  assert.ok(Math.abs(ok(fine.solve({ from: fine.carry(s) })).terminals.right.V) < 1e-12, 'and back to 0');
  const plain = compile(selective({ hmin: 1e-9, hmax: 1e-9 })), p = opened(plain);
  for (const [what, patch, want] of [['twice as long', { 'regions/el/length': 4e-8 }, 0], ['μ° lower', { 'materials/w/species/M+/mu0': -5000 }, -5000 / FARADAY], ['μ° much higher', { 'materials/w/species/M+/mu0': 1e5 }, 1e5 / FARADAY]]) {
    const next = plain.edit(patch), q = ok(next.carry(p));
    for (const [how, r] of [['carried', q], ['solved', ok(next.solve({ from: q }))]]) assert.ok(Math.abs(r.terminals.right.V - want) <= 1e-9 * (Math.abs(want) || 1), `${what}, ${how}: ${r.terminals.right.V} against ${want}`);
    near(amounts(q)['M+'], amounts(p)['M+'] * (want ? 1 : 2), 1e-12, `${what}: M+`);
  }
});

test('an edit at open circuit, live: the page reads the voltage its ions set, here and in a Worker, with nothing to be warned of', async () => {
  for (const opts of [{}, { worker: nodeWorker }]) {
    const lv = live(selective({ hmin: 1e-9, hmax: 1e-9 }), opts);
    try {
      await lv.ready;
      await lv.set({ I: { right: 0 } });
      const { result, info } = await lv.edit({ 'materials/w/species/M+/mu0': 2000 });
      assert.equal(info.start, 'carried');
      near(result.terminals.right.V, 2000 / FARADAY, 1e-9, 'V');
      assert.ok(!result.warnings.some((w) => w.amounts));
    } finally { lv.close(); }
  }
});

test('check() judges a cell at open circuit: its grid and its species\' order, on states its own carry made', () => {
  const dev = compile({ ...selective({ hmin: 5e-10, hmax: 5e-10 }), contacts: { ...selective({}).contacts, left: { capacitance: { C: 0.05, zeroCharge: 0 }, V: 0 } } });
  const r = ok(dev.solve({ from: ok(dev.solve({ V: { right: 0.05 } })), I: { right: 0 } })), report = check(r);
  for (const name of ['grid', 'order']) { const i = report.items.find((q) => q.name === name); assert.equal(i.ok, true, i.summary); }
  // (how far off this grid makes V, by the state alone. Truth: 16 times the cells, at the voltage where its film holds the same total)
  const fine = dev.regrid({ hmin: 5e-10 / 16, hmax: 5e-10 / 16 }), total = (q) => q.amounts.find((a) => a.label.startsWith('M+')).amount;
  let a = 0.04, b = 0.06;
  for (let k = 0; k < 30; k++) { const V = (a + b) / 2; if (total(ok(fine.solve({ from: ok(fine.solve({ V: { right: V } })), I: { right: 0 } }))) < total(r)) a = V; else b = V; }
  near(report.gridErrors.terminals.right.V, r.terminals.right.V - a, 0.1, 'how far off the grid makes V');
  near(ok(fine.carry(r)).terminals.right.V, a, 1e-5, 'and the state carried there is at that voltage');
});

test('stress cells, held at a voltage, at a current and open: each sealed ion\'s amount through a regrid and an edit', () => {
  let judged = 0;
  for (const family of ['cell', 'echem']) for (let k = 0; k < 24; k++) {
    const { def, plan } = families[family](rng(hash(family) + k)), dev = compile(def), r = dev.solve({ V: { [plan.side]: plan.V } });
    if (!r.ok) continue;
    // (an ion no contact passes and no reaction makes)
    const { spec } = ownerOf(r).model, used = JSON.stringify([def.contacts, def.interfaces, def.bulkReactions, def.ports]);
    const sealed = spec.species.filter((s) => s.z !== 0 && !used.includes(s.name)).map((s) => s.name).filter((n) => r.c[n]?.some(Number.isFinite) && !Object.values(dev.definition.materials).some((m) => m.conductor?.species === n));
    const wet = def.regions.filter((q) => !dev.definition.materials[q.material].conductor);
    for (const s of [r, dev.solve({ from: r, I: { [plan.side]: r.terminals[plan.side].current } }), dev.solve({ from: r, I: { [plan.side]: 0 } })]) for (const [f, next] of [[1, dev.regrid({ regions: Object.fromEntries(wet.map((q) => [q.name, { hmin: q.length / 500, hmax: q.length / 30 }])) })], ...(wet.length === 1 ? [[1.3, dev.edit({ [`regions/${wet[0].name}/length`]: 1.3 * wet[0].length })]] : [])]) {
      if (!s.ok) continue;
      const c = next.carry(s);
      if (!c.ok) continue;
      const a = amounts(s), b = amounts(c);
      if (Object.keys(r.interfaces).some((f) => Object.keys(r.interfaces[f].diffuse ?? {}).length)) continue; // (an analytic layer holds ions no profile shows)
      for (const n of sealed) { judged++; near(b[n], f * a[n], 1e-11, `${family} ${k}, length ×${f}: ${n}`); }
    }
  }
  assert.ok(judged >= 40, `${judged} amounts judged`);
});

test('an inner plane\'s adsorbate is its species\': another on the same sites is refused, not renamed', () => {
  const a = { sites: 2e-6, theta0: 0.5, k: 1e-3, mu0: -RT_DIFFUSE * Math.log(1000) }, def = saltCell({ V: 0, ions: [...NACL(), ['A', 0, 1], ['B', 0, 1]], inner: { right: { C: 0.8, adsorbates: { A: a } } } });
  for (const k of ['A', 'B']) delete def.contacts.right.species[k];
  delete def.interfaces[0].phi; def.interfaces[0].capacitance = { C: 0.2 };
  const dev = compile(def), r = ok(dev.solve()), theta = (q) => Object.values(q.interfaces['a|b'].adsorbates)[0].A.theta;
  const c = dev.edit({ 'interfaces/a|b/inner/right/adsorbates': { B: a } }).carry(r);
  assert.ok(!c.ok);
  assert.match(c.reason, /the new device has the adsorbate on the inner plane of face 'a\|b' on its right side .* nothing to say about/);
  // (the same species with another rate is the same amount)
  near(theta(ok(dev.edit({ 'interfaces/a|b/inner/right/adsorbates': { A: { ...a, k: 2e-3 } } }).carry(r))), theta(r), 1e-12, 'θ');
});

test('a carry to another T keeps each concentration where c_ref changes too', () => {
  const dev = compile({ T: 300, species: [{ name: 'A', z: 0 }], materials: { m: { epsr: 0, species: { A: { D: 1e-9, cRef: 1, mu0: 0 } } } }, regions: [{ name: 'a', material: 'm', length: 1e-6, c0: { A: 1 } }], contacts: { right: { species: { A: { type: 'equilibrium', mu: 0 } } } }, grid: { minCells: 10 } });
  // (μ° raised by RT ln 2 as c_ref doubles: the same solution, written from another reference)
  const next = dev.edit({ T: 400, 'materials/m/species/A/cRef': 2, 'materials/m/species/A/mu0': GAS_CONSTANT * 400 * Math.log(2) }), c = ok(next.carry(ok(dev.solve())));
  for (const v of c.c.A) near(v, 1, 1e-12, 'its concentration');
});

test('diodes and MOS stacks at the current they pass carry through a regrid and an edit, none refused: a gate keeps its charge, a contact whose carriers the other end supplies its voltage', () => {
  let judged = 0;
  for (const family of ['semi', 'mos']) for (let k = 0; k < 12; k++) {
    const { def, plan } = families[family](rng(hash(family) + k)), dev = compile(def), at = ok(dev.solve({ V: { [plan.side]: plan.V } })), r = dev.solve({ from: at, I: { [plan.side]: at.terminals[plan.side].current } });
    if (!r.ok) continue;
    const wet = def.regions.filter((q) => !dev.definition.materials[q.material].conductor), [name, sp] = Object.entries(dev.definition.materials[wet[0].material].species).find(([, v]) => v.D > 0), q = { ...dev.definition.grid };
    for (const next of [dev.regrid({ ...q, hmin: 0.6 * q.hmin, hmax: 0.6 * q.hmax }), dev.edit({ [`materials/${wet[0].material}/species/${name}/mu0`]: (sp.mu0 ?? 0) + 3000 })]) {
      const c = ok(next.carry(r), `${family} ${k}`), { V, charge: Q } = r.terminals[plan.side], now = c.terminals[plan.side];
      if (family === 'mos') assert.ok(Math.abs(now.charge - Q) <= 1e-9 * Math.abs(Q) + 1e-15, `${family} ${k}: ${Q} → ${now.charge} C/m²`);
      else assert.ok(Math.abs(now.V - V) <= 1e-12, `${family} ${k}: ${V} → ${now.V} V`);
      judged++;
    }
  }
  assert.ok(judged >= 40, `${judged} judged`);
});

test('a plate at its point of zero charge, on wall cells of 1e-15 m: carried at open circuit through every length, and its rounded zero said to be nothing', () => {
  // (demos/double-layer.html's cell: a blocking, pinned plate whose charge, 1e-17 C/m², is what a field times ε/h rounds to there)
  const debye = 9.6e-10, dev = compile({ T, species: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }], materials: { w: { epsr: 78, species: { 'M+': ion(1e-9), 'X-': ion(1e-9) } } }, regions: [{ name: 'el', material: 'w', length: 30 * debye, c0: { 'M+': 10, 'X-': 10 } }],
    contacts: { left: { phi: { type: 'pinned', zeroCharge: 0 }, V: 0 }, right: { terminal: 'X-', species: { 'M+': { type: 'equilibrium', offset: 0 }, 'X-': 'equilibrium' }, phi: 'bulk', V: 0 } }, grid: { hmin: 1e-15, hmax: debye / 3, ratio: 1.2 } });
  const r = ok(dev.solve({ from: ok(dev.solve()), I: { left: 0 } }));
  assert.ok(Math.abs(r.terminals.left.charge) < 1e-12, `${r.terminals.left.charge} C/m²`);
  for (const f of [1.0001, 1.01, 1.05, 1.1, 1.3]) { const c = ok(dev.edit({ 'regions/el/length': 30 * debye * f }).carry(r), `${f}`); assert.ok(!c.warnings.some((w) => w.amounts), `${f}: ${c.warnings.map((w) => w.message)}`); assert.ok(Math.abs(c.terminals.left.V - r.terminals.left.V) < 1e-9 * VT, `${f}: ${c.terminals.left.V} V`); }
});
