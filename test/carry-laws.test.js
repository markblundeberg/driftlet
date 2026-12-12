// What a carry keeps, read by the public numbers alone (src/carry.js rules 2, 2b and 3): each conserved law's total, the
// ions in the profiles, in a contact's box and on a plate together, before and after a regrid or an edit, at a
// voltage, at open circuit and while a current charges the cell. At a held current a carry can't keep them all:
// the claim here is that it never moves one unsaid, that what it says is what the profiles show, and that the
// remedy it gives is one.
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
const ok = (r) => { assert.ok(r.ok, r.reason); return r; };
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

const named = (c) => c.warnings.flatMap((w) => w.amounts ?? []);

test('a driven contact: free ions, ions in its box and charge on its plate together: each total a regrid or an edit moves is named, with its numbers, and none that it keeps', (t) => {
  let judged = 0, broken = 0, kept = 0;
  for (const left of ['anion', 'plate']) for (const right of ['uncharged', 'pinned']) for (const end of ['flat', 'barrier', 'well']) for (const [z, ball, bound] of [[1, false, false], [2, false, true], [1, true, true], [2, true, false]]) for (const epsr of left === 'plate' || right === 'pinned' ? [78] : [78, 0]) {
    const { M, def } = film({ left, right, epsr, end, z, ball, bound }), dev = compile(def), at = ok(dev.solve({ V: { right: 0.01 } })), r0 = ball ? R0 : undefined;
    // (each law with how a warning names it, and its weight there: the bound ion's and the charge's are the free ion's)
    const laws = (r) => { const a = amounts(r, r0); return [[(q) => /Q\/F on contact 'right'/.test(q), a[M] + (a.MS ?? 0) + r.terminals.right.charge / (z * FARADAY), a[M]], ...(bound ? [[(q) => /^S \+ MS in/.test(q), a.S + a.MS, 0]] : []), ...(left === 'plate' ? [[(q) => /^X- in/.test(q), a['X-'], 0]] : [])]; };
    const ways = { finer: () => dev.regrid({ hmin: 2e-10, hmax: 1e-9 }), coarser: () => dev.regrid({ minCells: 8 }), longer: () => dev.edit({ 'regions/el/length': 1.7 * L }), shorter: () => dev.edit({ 'regions/el/length': 0.6 * L }), up: () => dev.edit({ [`materials/w/species/${M}/mu0`]: 4000 }), down: () => dev.edit({ [`materials/w/species/${M}/mu0`]: -4000 }) };
    for (const [how, r] of [['held at V', at], ['open', ok(dev.solve({ from: at, I: { right: 0 } }))], ['charging', ok(dev.advance({ from: at, by: 1e-7, I: { right: ball ? 1e-12 : 50 }, promise: false }))]]) for (const [way, make] of Object.entries(ways)) {
      const c = ok(make().carry(r)), what = `${left}, ${right}, ε ${epsr}, ${end}, z ${z}${ball ? ', ball' : ''}${bound ? ', bound' : ''}, ${how}, ${way}`, said = named(c), before = laws(r), after = laws(c);
      // (one warning says it, never two)
      assert.ok(c.warnings.filter((w) => w.amounts).length <= 1, what);
      before.forEach(([is, a, free], k) => {
        if (how === 'held at V' && k === 0) return; // (the contact supplies it)
        const b = after[k][1], off = Math.abs(b - a) / Math.max(free, Math.abs(a)), m = said.find((q) => is(q.what));
        judged++;
        if (off > 3e-9) {
          broken++;
          assert.ok(m, `${what}: ${a} → ${b}, unsaid`);
          // (in the law's own multiple: z·Q/F, the ion's charge counted)
          assert.ok(Math.abs((m.after - m.before) / m.before - (b - a) / a) <= 1e-5 * Math.abs((b - a) / a) + 1e-14 * Math.max(1, free / Math.abs(a)), `${what}: ${m.what} ${m.before} → ${m.after}, the profiles' ${a} → ${b}`);
        } else if (off < 1e-10) { kept++; assert.ok(!m, `${what}: kept (${off}), and said to move`); }
      });
    }
  }
  t.diagnostic(`${judged} totals: ${kept} kept, ${broken} moved, each named`);
  assert.ok(judged >= 1200 && broken >= 500 && kept >= 400, `${judged} judged, ${broken} moved, ${kept} kept`);
});

// Contacts that pass one ion each, at open circuit: the film's ions can't leave, and where nothing flows and its ends
// carry no charge it is one Boltzmann profile, so V = 2V_T·ln(c/c_before) + Δμ°/F for the bulk concentration c.
const selective = {
  T, species: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }], materials: { w: { epsr: 78, species: { 'M+': ion(1e-9), 'X-': ion(1e-9) } } },
  regions: [{ name: 'el', material: 'w', length: 2e-8, c0: { 'M+': 10, 'X-': 10 } }],
  contacts: { left: { terminal: 'X-', species: { 'X-': 'equilibrium' }, phi: 'uncharged', V: 0 }, right: { terminal: 'M+', species: { 'M+': 'equilibrium' }, phi: 'uncharged', V: 0 } }, grid: { hmin: 1e-9, hmax: 1e-9 },
};
test('the remedy a moved amount\'s warning gives is one: the edited cell solved afresh at open circuit stands at the voltage its ions set, and a solve from the carried state keeps the moved amount', () => {
  const dev = compile(selective), p = ok(dev.solve({ from: ok(dev.solve()), I: { right: 0 } }));
  for (const [what, patch, want] of [['μ° lower', { 'materials/w/species/M+/mu0': -5000 }, -5000 / FARADAY], ['μ° higher', { 'materials/w/species/M+/mu0': 2000 }, 2000 / FARADAY]]) {
    const next = dev.edit(patch), c = ok(next.carry(p)), [m] = named(c), w = c.warnings.find((q) => q.amounts);
    assert.match(m.what, /^M\+ in region 'el' \+ Q\/F on contact 'right'$/, 'as r.amounts calls it');
    near(m.before, p.amounts.find((a) => a.label === m.what).amount, 1e-12, 'before, as r.amounts reads it'); near(m.after, c.amounts.find((a) => a.label === m.what).amount, 1e-12, 'after');
    assert.match(w.message, /conserves: M\+ in region 'el' .* went from .* to .* mol\/m² \(.*%.*solve the new device afresh, from no state/);
    near(amounts(ok(next.solve({ from: c })))['M+'], m.after, 1e-9, `${what}: a solve from it keeps the moved amount`);
    const fresh = ok(next.solve({ I: { right: 0 } }));
    near(fresh.terminals.right.V, want, 1e-9, `${what}, afresh: V`); near(amounts(fresh)['M+'], amounts(p)['M+'], 1e-12, `${what}, afresh: M+`);
  }
});

test('a page\'s slider is told: live().edit at open circuit carries the warning past its solve, here and in a Worker', async () => {
  for (const opts of [{}, { worker: nodeWorker }]) {
    const lv = live(selective, opts);
    try {
      await lv.ready;
      await lv.set({ I: { right: 0 } });
      const { result, info } = await lv.edit({ 'materials/w/species/M+/mu0': 2000 });
      assert.equal(info.start, 'carried');
      for (const list of [result.warnings, info.warnings]) assert.equal(list.filter((w) => w.amounts?.[0].what.startsWith('M+ in region')).length, 1);
      // (and an edit at a held voltage, which keeps every amount the contacts can't supply, says none)
      await lv.set({ V: { right: 0 } });
      assert.ok(!(await lv.edit({ 'materials/w/species/M+/mu0': 1000 })).result.warnings.some((w) => w.amounts));
    } finally { lv.close(); }
  }
});

test('check() at open circuit doesn\'t blame the grid, or the device, for an amount its own carry moved', () => {
  const dev = compile({ ...selective, contacts: { ...selective.contacts, left: { capacitance: { C: 0.05, zeroCharge: 0 }, V: 0 } } });
  const r = ok(dev.solve({ from: ok(dev.solve({ V: { right: 0.05 } })), I: { right: 0 } })), report = check(r);
  for (const name of ['grid', 'order']) { const i = report.items.find((q) => q.name === name); assert.equal(i.ok, null, i.summary); assert.match(i.summary, /the carry there changed what the device conserves \(M\+ in region 'el'.*not judged/); }
  // (what the state itself shows of its grid needs no carry. Truth: 16 times the cells, at the voltage where its film
  // holds the same total)
  const fine = dev.regrid({ hmin: 1e-9 / 16, hmax: 1e-9 / 16 }), total = (q) => q.amounts.find((a) => a.label.startsWith('M+')).amount;
  let a = 0.04, b = 0.06;
  for (let k = 0; k < 30; k++) { const V = (a + b) / 2; if (total(ok(fine.solve({ from: ok(fine.solve({ V: { right: V } })), I: { right: 0 } }))) < total(r)) a = V; else b = V; }
  near(report.gridErrors.terminals.right.V, r.terminals.right.V - a, 0.1, 'how far off the grid makes V');
  assert.match(report.items.find((q) => q.name === 'grid').summary, /By this grid's own estimate the worst is the right contact's voltage, about .* mV too low: that is from this state alone, and stands/);
});

test('stress cells, held at a voltage, at a current and open: each sealed ion\'s amount through a regrid and an edit', () => {
  let judged = 0;
  for (const family of ['cell', 'echem']) for (let k = 0; k < 24; k++) {
    const { def, plan } = families[family](rng(hash(family) + k)), dev = compile(def), r = dev.solve({ V: { [plan.side]: plan.V } });
    if (!r.ok) continue;
    // (an ion no contact passes and no reaction makes)
    const { spec } = ownerOf(r).model, used = JSON.stringify([def.contacts, def.interfaces, def.bulkReactions, def.ports]);
    const sealed = spec.species.filter((s) => s.z !== 0 && !used.includes(`"${s.name}"`) && !used.includes(`${s.name} `)).map((s) => s.name).filter((n) => r.c[n]?.some(Number.isFinite) && !Object.values(dev.definition.materials).some((m) => m.conductor?.species === n));
    const wet = def.regions.filter((q) => !dev.definition.materials[q.material].conductor);
    for (const s of [r, dev.solve({ from: r, I: { [plan.side]: r.terminals[plan.side].current } }), dev.solve({ from: r, I: { [plan.side]: 0 } })]) for (const next of [dev.regrid({ regions: Object.fromEntries(wet.map((q) => [q.name, { hmin: q.length / 500, hmax: q.length / 30 }])) }), dev.edit({ [`regions/${wet[0].name}/length`]: 1.3 * wet[0].length })]) {
      if (!s.ok) continue;
      const c = next.carry(s);
      if (!c.ok) continue;
      const a = amounts(s), b = amounts(c);
      if (Object.keys(r.interfaces).some((f) => Object.keys(r.interfaces[f].diffuse ?? {}).length)) continue; // (an analytic layer holds ions no profile shows)
      for (const n of sealed) { judged++; near(b[n], a[n], 1e-11, `${family} ${k}: ${n}`); }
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
