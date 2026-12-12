// What conservation can't see in a carry (src/carry.js rules 2 and 3): a state can hold every ion and still be wrong.
// A mirrored device's carry is the mirrored carry, and two identical ends stay identical; the order things
// are listed in changes nothing; an edit that changes nothing a state reads changes nothing, to the bit; a uniform shift of
// μ° shifts the voltages by it and moves no ion; an edit of size ε moves the state by O(ε); and four carries, the last
// back to the device they left, come home. Films, stacks and random cells, under every kind of drive, by the public numbers alone. (test/carry-laws.test.js has the totals.)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { families, rng, hash } from '../bench/families.js';

const T = 300, RT = GAS_CONSTANT * T, VT = RT / FARADAY, L = 4e-8;
const ok = (r, what = '') => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const ion = (D, mu0 = 0) => ({ D, cRef: 10, mu0 });

// contacts: 'M' or 'X' passes that ion alone, uncharged, 'Mp' with a pinned plate, 'MX' both ions, 'plate' neither, on 0.05 F/m²,
// 'pinned' neither, on a pinned one; gate: a port's plate over the middle; tap: a port that exchanges M over a window, uncharged
const CONTACT = {
  M: () => ({ terminal: 'M+', species: { 'M+': 'equilibrium' }, phi: 'uncharged', V: 0 }), X: () => ({ terminal: 'X-', species: { 'X-': 'equilibrium' }, phi: 'uncharged', V: 0 }),
  Mp: () => ({ terminal: 'M+', species: { 'M+': 'equilibrium' }, phi: { type: 'pinned', zeroCharge: 0 }, V: 0 }), MX: () => ({ terminal: 'M+', species: { 'M+': 'equilibrium', 'X-': { type: 'equilibrium', offset: 0 } }, phi: 'uncharged', V: 0 }),
  plate: () => ({ capacitance: { C: 0.05, zeroCharge: 0 }, V: 0 }), pinned: () => ({ phi: { type: 'pinned', zeroCharge: 0 }, V: 0 }),
};
function device({ left, right, epsr = 78, bound, gate, tap, hill, two, h = 2e-9 }) {
  const ions = (mu = 0) => ({ 'M+': ion(1e-9, mu), 'X-': ion(1e-9, mu), ...(bound && { S: ion(bound === 'fixed' ? 0 : 1e-10), MS: ion(bound === 'fixed' ? 0 : 1e-10) }) });
  const c0 = { 'M+': 10, 'X-': bound ? 12 : 10, ...(bound && { S: 2, MS: 2 }) }, grade = hill && { grade: { species: { 'M+': { mu0: { x: [0, 0.2 * L, 0.8 * L, L], values: hill } } } } };
  return {
    T, species: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }, ...(bound ? [{ name: 'S', z: 0 }, { name: 'MS', z: 1 }] : [])],
    materials: { w: { epsr, species: ions() }, ...(two && { v: { epsr, species: ions(1500) } }) },
    regions: two ? [{ name: 'a', material: 'w', length: L / 2, c0 }, { name: 'b', material: 'v', length: L / 2, c0 }] : [{ name: 'a', material: 'w', length: L, c0, ...grade }],
    ...(two && { interfaces: { 'a|b': { dipole: 0 } } }),
    contacts: { left: CONTACT[left](), right: CONTACT[right]() },
    ...((gate || tap) && { ports: { ...(gate && { gate: { region: 'a', window: [0.25 * L, 0.75 * L], area: 1e7, capacitance: { C: 0.05, zeroCharge: 0 }, V: 0 } }), ...(tap && { tap: { region: 'a', window: tap, terminal: 'M+', species: { 'M+': 'equilibrium' }, V: 0 } }) } }),
    ...(bound && { bulkReactions: [{ equation: 'M+ + S = MS', kf: { w: 1e6, ...(two && { v: 1e6 }) } }] }),
    grid: { hmin: h / 4, hmax: h },
  };
}
// [a device, what's held, the voltage it is first solved at]: which terminals are then driven by a current or behind R
const CASES = {
  'a cell, open': [{ left: 'plate', right: 'M' }, { right: 0 }, { right: 0.03 }],
  'a cell on a pinned plate, open': [{ left: 'plate', right: 'Mp' }, { right: 0 }, { right: 0.03 }],
  'selective ends, open': [{ left: 'X', right: 'M' }, { right: 0 }, {}],
  'selective ends, neutral, open': [{ left: 'X', right: 'M', epsr: 0 }, { right: 0 }, {}],
  'a contact that passes both ions, open': [{ left: 'plate', right: 'MX' }, { right: 0 }, { right: 0.03 }],
  'bound to mobile sites, open': [{ left: 'plate', right: 'M', bound: 'mobile' }, { right: 0 }, { right: 0.03 }],
  'bound to fixed sites, open': [{ left: 'plate', right: 'M', bound: 'fixed' }, { right: 0 }, { right: 0.03 }],
  'two identical ends, open, over a gate': [{ left: 'M', right: 'M', gate: true }, { left: 0, right: 0 }, {}],
  'a stack of two, open': [{ left: 'plate', right: 'M', two: true }, { right: 0 }, { right: 0.03 }],
  'a well at the end, open': [{ left: 'plate', right: 'M', hill: [0, 0, 0, -4000] }, { right: 0 }, { right: 0.03 }],
  'a tap over the whole film, open': [{ left: 'plate', right: 'plate', tap: [0, L] }, { tap: 0 }, { tap: 0.01 }],
  'a tap over its middle, open': [{ left: 'plate', right: 'plate', tap: [0.4 * L, 0.6 * L] }, { tap: 0 }, { tap: 0.01 }],
  'a blocking cell, open': [{ left: 'plate', right: 'plate' }, { right: 0 }, { right: 0.05 }],
  'a blocking cell on a pinned plate, open': [{ left: 'plate', right: 'pinned' }, { right: 0 }, { right: 0.05 }],
};
// the states a device is carried from: at its voltage, open, with a current for 0.1 µs, and behind a resistance
function states(dev, held, V) {
  const at = ok(dev.solve(Object.keys(V).length ? { V } : {})), names = Object.keys(held), all = (x) => Object.fromEntries(names.map((n) => [n, x]));
  const open = ok(dev.solve({ from: at, I: held }));
  return [['held at V', at], ['open', open], ['charging', ok(dev.advance({ from: open, by: 1e-7, I: names.length > 1 ? { [names[0]]: 20, [names[1]]: 5 } : all(20), promise: false }))],
    ['behind R', ok(dev.advance({ from: open, by: 1e-8, V: all(0.02), R: all(1e-3), promise: false }))]];
}
const EDITS = { finer: (d) => d.regrid({ hmin: 3e-10, hmax: 1.5e-9 }), coarser: (d) => d.regrid({ hmin: 1e-9, hmax: 4e-9 }), 'μ° up': (d) => d.edit({ 'materials/w/species/M+/mu0': 2000 }), 'μ° down': (d) => d.edit({ 'materials/w/species/M+/mu0': -5000 }), 'ε': (d) => d.edit({ 'materials/w/epsr': d.definition.materials.w.epsr ? 40 : 0 }), longer: (d) => d.edit({ 'regions/a/length': 1.3 * d.definition.regions[0].length }) };

// the largest difference between two results that should be one, node by node (back: the second read from its right end):
// concentrations of their largest, φ and V in V_T, charges of 1e-3 C/m²
function apart(a, b, { back = false, swap = (n) => n } = {}) {
  let worst = { by: 0, at: 'nothing' };
  const see = (x, at) => { if (!(x <= worst.by)) worst = { by: x, at }; }, N = a.x.length, j = (k) => (back ? N - 1 - k : k);
  assert.equal(N, b.x.length);
  for (const n of Object.keys(a.c)) { let top = 0; for (const v of a.c[n]) if (Number.isFinite(v)) top = Math.max(top, v); for (let k = 0; k < N; k++) if (Number.isFinite(a.c[n][k])) see(Math.abs(a.c[n][k] - b.c[n][j(k)]) / top, `${n} at node ${k}`); }
  const gauge = a.phi[0] - b.phi[j(0)];
  for (let k = 0; k < N; k++) see(Math.abs(a.phi[k] - b.phi[j(k)] - (back ? gauge : 0)) / VT, `φ at node ${k}`);
  for (const t of Object.keys(a.terminals)) { const u = a.terminals[t], v = b.terminals[swap(t)]; see(Math.abs(u.V - v.V - (back ? gauge : 0)) / VT, `V of ${t}`); see(Math.abs(u.charge - v.charge) / 1e-3, `${t}'s charge`); }
  return worst;
}
function every(run) {
  let judged = 0;
  for (const [what, [opts, held, V]] of Object.entries(CASES)) judged += run(what, opts, held, V) ?? 0;
  return judged;
}

test('a mirrored device gives the mirrored carry', () => {
  const swap = (n) => ({ left: 'right', right: 'left' }[n] ?? n), turn = (o) => Object.fromEntries(Object.entries(o).map(([k, v]) => [swap(k), v]));
  const judged = every((what, opts, held, V) => {
    if (opts.two) return 0; // (its regions' names would swap too)
    const hill = opts.hill && [...opts.hill].reverse(), tap = opts.tap && [L - opts.tap[1], L - opts.tap[0]], other = { ...opts, left: opts.right, right: opts.left, hill, tap };
    const a = compile(device(opts)), b = compile(device(other)), A = states(a, held, V), B = states(b, turn(held), turn(V));
    let n = 0;
    for (const [way, make] of Object.entries(EDITS)) { if (way === 'longer' && (tap || hill || opts.gate)) continue; // (those stay where they were in x)
 const x = make(a), y = make(b); A.forEach(([how, s], k) => { const p = ok(x.carry(s), `${what}, ${how}, ${way}`), q = ok(y.carry(B[k][1])), w = apart(p, q, { back: true, swap }); n++; assert.ok(w.by < 1e-7, `${what}, ${how}, ${way}: ${w.at} ${w.by}`); }); }
    return n;
  });
  assert.ok(judged >= 250, `${judged}`);
});

test('two identical ends stay identical, through every edit and on from it', () => {
  for (const gate of [true, false]) for (const epsr of [78, 0]) {
    if (gate && !epsr) continue; // (a plate over a neutral film charges nothing)
    // (without a gate, its reference is a tap in the middle held at 0 V)
    const dev = compile(device({ left: 'M', right: 'M', gate, epsr, ...(!gate && { tap: [0.45 * L, 0.55 * L] }) })), r = ok(dev.solve({ from: ok(dev.solve()), I: { left: 0, right: 0 } }));
    for (const [way, make] of Object.entries(EDITS)) {
      if (way === 'longer') continue; // (the window stays where it was in x, off the middle)
      const next = make(dev), c = ok(next.carry(r), way), on = ok(next.advance({ from: c, by: 1e-9, record: { times: [1e-12, 1e-10, 1e-9] } }));
      const { left, right } = c.terminals, where = `${gate ? 'gated' : 'tapped'}, ε ${epsr}, ${way}`;
      assert.ok(Math.abs(left.V - right.V) < 1e-9 * VT, `${where}: ${left.V} and ${right.V} V`);
      for (let k = 0; k < on.trace.t.length; k++) assert.ok(Math.abs(on.trace.terminals.left.V[k] - on.trace.terminals.right.V[k]) < 1e-6 * VT, `${where}, ${on.trace.t[k]} s on`);
    }
  }
});

test('the order the species, the reactions\' sides and the ports are listed in changes nothing', () => {
  const judged = every((what, opts, held, V) => {
    const def = device({ ...opts, gate: !opts.two }), turned = { ...def, species: [...def.species].reverse(), ports: Object.fromEntries(Object.entries(def.ports ?? {}).reverse()), contacts: { right: def.contacts.right, left: def.contacts.left }, ...(def.bulkReactions && { bulkReactions: [{ equation: 'S + M+ = MS', kf: def.bulkReactions[0].kf }] }) };
    if (opts.epsr === 0 || opts.two) { delete def.ports; delete turned.ports; }
    const a = compile(def), b = compile(turned), A = states(a, held, V), B = states(b, held, V);
    let n = 0;
    for (const [way, make] of Object.entries(EDITS)) { if (way === 'longer' && opts.tap?.[0] === 0) continue; const x = make(a), y = make(b); A.forEach(([how, s], k) => { const w = apart(ok(x.carry(s), `${what}, ${how}, ${way}`), ok(y.carry(B[k][1]))); n++; assert.ok(w.by < 1e-7, `${what}, ${how}, ${way}: ${w.at} ${w.by}`); }); }
    return n;
  });
  assert.ok(judged >= 300, `${judged}`);
});

test('an edit of what no state reads, a diffusivity or a rate, leaves every number a driven state shows as it was, to the bit', () => {
  const judged = every((what, opts, held, V) => {
    const dev = compile(device(opts));
    let n = 0;
    for (const patch of [{ 'materials/w/species/M+/D': 2e-9 }, ...(opts.bound ? [{ 'bulkReactions/0/kf': { w: 1e5 } }] : [])]) for (const [how, s] of states(dev, held, V)) {
      const c = ok(dev.edit(patch).carry(s), `${what}, ${how}`);
      // (a neutral film's φ is what makes its ions' currents one, so a D does move it, at rest by rounding)
      const same = (a, b) => Object.is(a, b) || (opts.epsr === 0 && Math.abs(a - b) <= 1e-11 * Math.max(Math.abs(b), 1e-2));
      for (const k of Object.keys(s.c)) c.c[k].forEach((v, g) => assert.ok(same(v, s.c[k][g]), `${what}, ${how}: ${k} at node ${g}, ${s.c[k][g]} → ${v}`));
      if (opts.epsr === 0 && how !== 'held at V' && how !== 'open') { n++; continue; } // (passing a current, its φ and V are the new D's)
      c.phi.forEach((v, g) => assert.ok(same(v, s.phi[g]), `${what}, ${how}: φ at node ${g}, ${s.phi[g]} → ${v}`));
      for (const t of Object.keys(s.terminals)) assert.ok(same(c.terminals[t].V, s.terminals[t].V) && same(c.terminals[t].charge, s.terminals[t].charge), `${what}, ${how}: ${t}, ${s.terminals[t].V} V → ${c.terminals[t].V}`);
      n++;
    }
    return n;
  });
  assert.ok(judged >= 50, `${judged}`);
});

test('a uniform shift of the ion\'s μ° shifts the voltage of every open contact that passes it by Δμ°/F, and moves no ion', () => {
  let judged = 0;
  for (const [what, [opts, held, V]] of Object.entries(CASES)) {
    if (opts.bound || opts.two || opts.right === 'plate' && !opts.tap || ['MX', 'pinned'].includes(opts.right)) continue; // (a partner or a layer whose μ° stays, a contact that passes both, none that passes it)
    const dev = compile(device(opts)), patch = (d) => (opts.hill ? { 'regions/a/grade': { species: { 'M+': { mu0: { x: [0, 0.2 * L, 0.8 * L, L], values: opts.hill.map((v) => v + d) } } } } } : { 'materials/w/species/M+/mu0': d });
    for (const [how, s] of states(dev, held, V)) {
      if (how === 'held at V') continue;
      for (const d of [1, 2000, -8000]) {
        // (behind R over a neutral film, whose V its current sets at once, the drop across R moves with it)
        const c = ok(dev.edit(patch(d)).carry(s), `${what}, ${how}`), pinned = opts.right === 'Mp', near = how === 'behind R' && opts.epsr === 0 ? 1e-3 : 1e-9;
        for (const t of Object.keys(held)) if (!pinned) assert.ok(Math.abs(c.terminals[t].V - s.terminals[t].V - d / FARADAY) < 1e-10 * VT + near * Math.abs(d / FARADAY), `${what}, ${how}, ${d} J/mol: ${t} ${s.terminals[t].V} → ${c.terminals[t].V} V`);
        // (a pinned plate's end box holds what the plate sets, whatever its voltage: there the ions do move)
        if (!pinned) for (const n of Object.keys(s.c)) c.c[n].forEach((v, g) => assert.ok(Math.abs(v - s.c[n][g]) <= (near > 1e-9 ? 1e-4 : 1e-9) * s.c[n][g], `${what}, ${how}, ${d} J/mol: ${n} at node ${g}, ${s.c[n][g]} → ${v}`));
        judged++;
      }
    }
  }
  assert.ok(judged >= 50, `${judged}`);
});

test('an edit of size ε moves the state by O(ε): ten times smaller, ten times less, down to nothing', () => {
  const ways = { 'μ°': (d, e) => d.edit({ 'materials/w/species/M+/mu0': e * RT }), length: (d, e) => d.edit({ 'regions/a/length': (1 + e) * d.definition.regions[0].length }), 'ε': (d, e) => d.edit({ 'materials/w/epsr': (1 + e) * d.definition.materials.w.epsr }) };
  const judged = every((what, opts, held, V) => {
    const dev = compile(device(opts));
    let n = 0;
    for (const [how, s] of states(dev, held, V)) for (const [way, make] of Object.entries(ways)) {
      if ((way === 'ε' && opts.epsr === 0) || (way === 'length' && opts.tap?.[0] === 0)) continue; // (a film longer than the tap that held all of it has levels the state doesn't)
      const by = [1e-3, 1e-4, 1e-5].map((e) => ({ e, ...apart(ok(make(dev, e).carry(s), `${what}, ${how}, ${way}`), s) })), where = `${what}, ${how}, ${way}`;
      for (const { e, by: d, at } of by) assert.ok(d <= 100 * e, `${where}: ${e} moves ${at} by ${d}`);
      if (by[0].by > 1e-5) for (const k of [0, 1]) assert.ok(Math.abs(by[k].by / by[k + 1].by - 10) < 1, `${where}: ${by.map((q) => q.by)}`);
      n++;
    }
    return n;
  });
  assert.ok(judged >= 140, `${judged}`);
});

test('there and back: random cells of up to a millimetre, carried to a finer grid, another μ°, a longer region and home, read the voltage they left with, to what their layers haven\'t relaxed of the edits', () => {
  // (a difference of 1e-6 between two ions' totals, left as charge through the bulk, is volts across a millimetre:
  // each ion's amount kept box by box, one of these came home 9 kV off with every total right)
  let home = 0;
  for (const family of ['cell', 'echem']) for (let k = 0; k < 24; k += 1) {
    const { def, plan } = families[family](rng(hash(family) + k)), dev = compile(def), r = dev.solve({ V: { [plan.side]: plan.V } });
    if (!r.ok || Math.abs(r.terminals[plan.side].current) > 1e12) continue; // (a state no cell is in: 1e26 A/m²)
    const D = dev.definition, wet = D.regions.filter((q) => !D.materials[q.material].conductor), m = wet[0].material, [name, sp] = Object.entries(D.materials[m].species).find(([, v]) => v.D > 0);
    const finer = dev.regrid({ regions: Object.fromEntries(wet.map((q) => [q.name, { hmin: q.length / 1500, hmax: q.length / 30 }])) }), up = finer.edit({ [`materials/${m}/species/${name}/mu0`]: (sp.mu0 ?? 0) + 800 }), longer = up.edit({ [`regions/${wet[0].name}/length`]: 1.2 * wet[0].length });
    for (const I of [r.terminals[plan.side].current, 0]) {
      const s = dev.solve({ from: r, I: { [plan.side]: I } });
      if (!s.ok) continue;
      let q = s;
      for (const d of [finer, up, longer, dev]) { q = d.carry(q); if (!q.ok) break; }
      if (!q.ok) { assert.match(q.reason, /Newton exceeded 24 iterations at φ/, `${family} ${k}`); continue; } // (cell 10: its layers on the coarse grid, at a held voltage too)
      home++;
      const off = (r) => Math.abs(r.terminals[plan.side].V - s.terminals[plan.side].V), what = `${family} ${k}, I ${I}: ${s.terminals[plan.side].V} V`;
      assert.ok(off(q) < 1e-2, `${what} → ${q.terminals[plan.side].V}`);
      assert.ok(off(ok(dev.solve({ from: q }))) < 1e-9, `${what}, solved: off by ${off(dev.solve({ from: q }))}`);
      const grid = finer.carry(s), there = grid.ok && dev.carry(grid);
      if (there.ok) assert.ok(off(there) < 1e-5, `${what}, to the finer grid and back: off by ${off(there)}`);
    }
  }
  assert.ok(home >= 50, `${home} came home`);
});
