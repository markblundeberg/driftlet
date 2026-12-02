import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, GAS_CONSTANT, FARADAY } from '../src2/index.js';
import { semiconductor, level, traces, speciesRole, KitError } from '../src2/kit.js';
import { bandDiagram } from '../src2/plot.js';
import { cell, cellDef, pn, pnDef, ND, NA, silver, paths, points, yRead, xRead, yTicks, xTicks } from './plot-fixtures.js';

// What a reader sees in a level diagram, read back off the drawn SVG through its own tick labels,
// against the result's numbers at its nodes and against the textbook: the energy-up band diagram of
// a silicon pn junction (E_c − E_F in each bulk from N_c, N_v and the doping, the gap, the built-in
// step, the quasi-Fermi levels meeting at each ohmic contact), and the species voltages and redox
// level of a silver cell at equilibrium (the couple's level at the metals' Fermi level, Nernst's
// shift from its standard level).

// Each drawn line's points read back to (x in m, value), by its title.
function drawn(svg) {
  const y = yRead(svg), x = xRead(svg), out = {};
  for (const p of paths(svg)) if (p.title && !/l6 4.5/.test(p.d)) out[p.title] = points(p.d).map((q) => ({ move: q.move, x: x(q.px), v: y(q.py) }));
  return out;
}
// a line's value read off the picture at node g of r (the line finite at every node: one point each)
const at = (line, r, g) => {
  assert.equal(line.length, r.x.length, 'a point per node');
  assert.ok(Math.abs(line[g].x - r.x[g]) < 1e-3 * (r.x.at(-1) - r.x[0]), `point ${g} drawn at x = ${line[g].x}, the node is at ${r.x[g]}`);
  return line[g].v;
};
const node = (r, x, region) => r.x.findIndex((v, g) => v >= x && r.region[g] === region);

const Si = semiconductor('Si').materials.Si, VT = (GAS_CONSTANT * 300) / FARADAY;
const Nc = Si.species['e-'].cRef, Nv = Si.species['h+'].cRef, Eg = (Si.species['h+'].mu0 + Si.species['e-'].mu0) / FARADAY;
// a pixel's worth in eV (0.01 px rounding on a ~1.8 eV axis over 256 px is 7e-5), and the bulks'
// departures from the textbook's full ionisation and Boltzmann statistics (n/N_c ~ 4e-3)
const PIX = 2e-4, BULK = 5e-4;

test('the energy-up band diagram of a pn junction at equilibrium: what a reader measures off it is the textbook', () => {
  const r = pn(0), svg = bandDiagram(r, { energy: true }), L = drawn(svg);
  assert.deepEqual(Object.keys(L).sort(), ['E_Fn', 'E_Fp', 'E_c', 'E_v']);
  // Energy up: the tick labels rise up the page (SVG's y runs down), and x runs left to right.
  const yt = yTicks(svg), xt = xTicks(svg);
  for (let k = 1; k < yt.length; k++) assert.ok(+yt[k].label > +yt[k - 1].label && yt[k].px < yt[k - 1].px, `y ticks ${yt.map((t) => `${t.label}@${t.px}`)}`);
  for (let k = 1; k < xt.length; k++) assert.ok(+xt[k].label > +xt[k - 1].label && xt[k].px > xt[k - 1].px, 'x ticks');
  // The picture is the result's own numbers, E = −V, at every node.
  for (let g = 0; g < r.x.length; g += 7) {
    assert.ok(Math.abs(at(L.E_c, r, g) + r.Vstd['e-'][g]) < PIX, `E_c at node ${g}`);
    assert.ok(Math.abs(at(L.E_v, r, g) + r.Vstd['h+'][g]) < PIX, `E_v at node ${g}`);
    assert.ok(Math.abs(at(L.E_Fn, r, g) + r.V['e-'][g]) < PIX, `E_Fn at node ${g}`);
    // At equilibrium one Fermi level, flat at the wires' 0 V, the conduction band on top, the gap Eg.
    assert.ok(Math.abs(at(L.E_Fn, r, g)) < PIX && Math.abs(at(L.E_Fp, r, g)) < PIX, `E_F at node ${g}`);
    assert.ok(Math.abs(at(L.E_c, r, g) - at(L.E_v, r, g) - Eg) < PIX, `E_c − E_v at node ${g}`);
  }
  assert.ok(Math.abs(Eg - 1.12) < 0.01, `silicon's gap at 300 K, ${Eg} eV`);
  // In each bulk, E_c − E_F = kT ln(N_c/N_D) and E_F − E_v = kT ln(N_v/N_A) (full ionisation, n ≪ N_c).
  const gn = node(r, 0.5e-6, 0), gp = node(r, 1.75e-6, 1);
  const n = { c: at(L.E_c, r, gn), F: at(L.E_Fn, r, gn) }, p = { v: at(L.E_v, r, gp), F: at(L.E_Fp, r, gp), c: at(L.E_c, r, gp) };
  assert.ok(Math.abs(n.c - n.F - VT * Math.log(Nc / ND)) < BULK, `n bulk: E_c − E_F = ${n.c - n.F} eV, kT ln(N_c/N_D) = ${VT * Math.log(Nc / ND)}`);
  assert.ok(Math.abs(p.F - p.v - VT * Math.log(Nv / NA)) < BULK, `p bulk: E_F − E_v = ${p.F - p.v} eV, kT ln(N_v/N_A) = ${VT * Math.log(Nv / NA)}`);
  // The band steps up from n to p by the built-in voltage, kT ln(N_D N_A/n_i²), n_i² = N_c N_v e^{−Eg/kT}.
  const ni2 = Nc * Nv * Math.exp(-Eg / VT), Vbi = VT * Math.log((ND * NA) / ni2);
  assert.ok(Math.abs(p.c - n.c - Vbi) < 2 * BULK, `the step in E_c: ${p.c - n.c} eV, the built-in ${Vbi} V`);
  assert.ok(Vbi > 0.7 && Vbi < 0.85, `${Vbi}`);
});

test('under forward bias the quasi-Fermi levels split by the bias, each meeting the other at an ohmic contact', () => {
  const V = 0.3, r = pn(V), L = drawn(bandDiagram(r, { energy: true })), last = r.x.length - 1;
  // The wires hold E_F = −qV: 0 on the n side, −0.3 eV on the p side, both carriers at the metal's.
  for (const line of [L.E_Fn, L.E_Fp]) {
    assert.ok(Math.abs(at(line, r, 0)) < PIX, 'at the n contact');
    assert.ok(Math.abs(at(line, r, last) + V) < PIX, 'at the p contact');
  }
  // Across the junction, each flat where it's the majority's: split by the bias (low injection).
  const gj = node(r, 1e-6, 0);
  assert.ok(Math.abs(at(L.E_Fn, r, gj) - at(L.E_Fp, r, gj) - V) < 2e-3, `E_Fn − E_Fp at the junction: ${at(L.E_Fn, r, gj) - at(L.E_Fp, r, gj)}`);
  for (let g = 0; g <= last; g += 5) assert.ok(at(L.E_c, r, g) > at(L.E_Fn, r, g) && at(L.E_Fp, r, g) > at(L.E_v, r, g), `inside the gap at node ${g}`);
  // The bands' step is the built-in less the bias (each bulk's E_c − E_F still the textbook's).
  const gn = node(r, 0.5e-6, 0), gp = node(r, 1.75e-6, 1);
  const step = at(L.E_c, r, gp) - at(L.E_c, r, gn), Vbi = VT * Math.log((ND * NA) / (Nc * Nv * Math.exp(-Eg / VT)));
  assert.ok(Math.abs(step - (Vbi - V)) < 2 * BULK, `the step in E_c under ${V} V: ${step}, Vbi − V = ${Vbi - V}`);
});

test('a silver cell at equilibrium: species voltages are μ̄/(zF), and the couple’s level sits at the metals’ Fermi level, Nernst’s shift from its standard', () => {
  const r = cell(0);
  const svg = bandDiagram(r, { levels: [{ half: silver }, { half: silver, standard: true }] }), L = drawn(svg);
  const VTc = (GAS_CONSTANT * 298.15) / FARADAY;
  // the lines drawn in the electrolyte only start at its first node: index them by node
  const inside = r.x.map((_, g) => g).filter((g) => r.region[g] === 1);
  const g = inside[inside.length >> 1], k = inside.indexOf(g);
  const read = (title) => {
    const line = L[title];
    assert.equal(line.filter((q) => q.move).length, 1, `${title}: one stretch, in the electrolyte`);
    assert.ok(Math.abs(line[k].x - r.x[g]) < 1e-9, `${title}: drawn at the node`);
    return line[k].v;
  };
  const tol = 3e-4; // a pixel on this axis, which spans the NO₃⁻ levels near −1.15 V
  assert.ok(Math.abs(read('V_Ag⁺') - r.mu['Ag+'][g] / FARADAY) < tol, 'V_Ag⁺ = μ̄/F');
  assert.ok(Math.abs(read('V_NO₃⁻') + r.mu['NO3-'][g] / FARADAY) < tol, 'V_NO₃⁻ = −μ̄/F');
  // Ideal ions: V − V° = (kT/zq) ln(c/c_ref), with the bulk near its 10 mM.
  assert.ok(Math.abs(r.c['Ag+'][g] / 10 - 1) < 0.02, `${r.c['Ag+'][g]}`);
  assert.ok(Math.abs(read('V_Ag⁺') - read('V°_Ag⁺') - VTc * Math.log(r.c['Ag+'][g] / 1000)) < tol, 'Ag⁺ against its standard level');
  // The couple at equilibrium with the wires: its level is the metals' Fermi level (0 V), flat.
  const metal = L['V_e⁻'].map((q) => q.v);
  for (const v of metal) assert.ok(Math.abs(v) < tol, `the metals' Fermi level ${v}`);
  for (const q of L['Ag⁺ + e⁻ = Ag(s)']) assert.ok(Math.abs(q.v) < tol, `the couple's level ${q.v} at ${q.x}`);
  // and Nernst: the level less the standard level is kT/q ln(c/c°)
  assert.ok(Math.abs(read('Ag⁺ + e⁻ = Ag(s)') - read('V° Ag⁺ + e⁻ = Ag(s)') - VTc * Math.log(r.c['Ag+'][g] / 1000)) < tol);
  // the same numbers as the kit's level(), which reads Ag⁺'s charge from the device: at μ̄ = 0
  // exactly (in equilibrium with a wire at 0 V) the result alone can't show it, so a copy of the
  // result is refused by level() and drawn by traces() with its definition
  assert.ok(r.mu['Ag+'].every((m) => m === 0 || Number.isNaN(m)));
  const lv = level(r, silver);
  assert.ok(Math.abs(read('Ag⁺ + e⁻ = Ag(s)') - lv[g]) < tol);
  const copy = structuredClone(r), definition = compile(cellDef(0)).definition;
  assert.throws(() => level(copy, silver), (e) => e instanceof KitError && /'Ag\+' is at μ̄ = 0 exactly wherever it is/.test(e.message));
  assert.deepEqual(traces(copy, { definition, levels: [{ half: silver }] }).series.at(-1).y, traces(r, { levels: [{ half: silver }] }).series.at(-1).y);
});

test('a result knows its device; a copy (posted from a Worker) is drawn with its definition, and refused without it', () => {
  const dev = compile(pnDef(0.2)), r = dev.solve(), copy = structuredClone(r);
  assert.throws(() => traces(copy), (e) => e instanceof KitError && /a copy \(spread, cloned or posted from a Worker\)[^]*traces\(r, \{ definition: dev\.definition \}\)/.test(e.message));
  assert.throws(() => bandDiagram(copy), (e) => e instanceof KitError && /a copy/.test(e.message));
  assert.throws(() => speciesRole(copy, 'e-'), (e) => e instanceof KitError && /speciesRole\(dev\.definition, name\)/.test(e.message));
  const norm = (s) => s.replace(/driftlet-plot-[a-z0-9]+-\d+/g, 'ID');
  assert.equal(norm(bandDiagram(copy, { energy: true, definition: dev.definition })), norm(bandDiagram(r, { energy: true })));
  assert.deepEqual(speciesRole(dev.definition, 'h+'), speciesRole(r, 'h+'));
  // another device's definition would label the lines wrongly: refused
  assert.throws(() => traces(copy, { definition: compile(cellDef()).definition }), (e) => e instanceof KitError && /no species 'h\+'/.test(e.message));
  assert.throws(() => traces(copy, { definition: { ...dev.definition, regions: dev.definition.regions.slice(0, 1) } }), (e) => e instanceof KitError && /region 1, and the definition has 1/.test(e.message));
  // Each verb's result: an advance and a carry draw; a branch's point is solved from (warm), and
  // impedance, stability and a failed call are refused naming what to draw instead.
  const a = dev.advance({ from: r, by: 1e-9, V: { right: 0.25 } });
  assert.deepEqual(traces(a).series.map((s) => s.id), traces(r).series.map((s) => s.id));
  const c = dev.regrid({ hmin: 2e-9, hmax: 40e-9 }).carry(r);
  assert.equal(traces(c).x.length, c.x.length);
  const br = dev.branch({ from: r, terminal: 'right', to: 0.3 });
  assert.throws(() => traces(br), (e) => e instanceof KitError && /dev\.solve\(\{ from: br\.points\[k\]\.state \}\)/.test(e.message));
  const pt = dev.solve({ from: br.points[3].state });
  assert.ok(pt.ok && Math.abs(traces(pt, { energy: true }).series.find((s) => s.id === 'V:h+').y.at(-1) + br.points[3].V) < 1e-12);
  assert.throws(() => traces(dev.impedance({ from: r, terminal: 'right', f: [1e3] })), (e) => e instanceof KitError && /an impedance result holds no state to draw/.test(e.message));
  const failed = { kind: 'solve', ok: false, reason: 'Newton stalled' };
  assert.throws(() => traces(failed), (e) => e instanceof KitError && /the solve failed, so it has no state to draw: Newton stalled/.test(e.message));
});
