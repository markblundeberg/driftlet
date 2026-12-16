// record.probes, the facade's (api.js advance; 1.x's advance probes, #78): what a detector inside the
// device reads at each time a record lands on.
//
// CONTRACT
//
// probeReader(model, probes, fail) → read(state) → number[], one reading per probe, of a state as
// solution() reads it (readout.js): the same numbers as the result's own readouts, so a probe at a call's
// end is its end state's. fail(message) throws (the facade's CallError); every probe is checked by name
// before any step. The forms:
//   { x, species, quantity: 'c' (mol/m³, the default) | 'mu' (J/mol) | 'V' (the species voltage μ̄/zF, V),
//     region? }  a species at a point
//   { x, quantity: 'phi', region? }  φ (V) at a point
//   { interface: 'A|B', flux: species }  a species' flux through a face (mol/(m²·s), toward +x), as
//     r.interfaces['A|B'].flux reports it: by a tie, or through a membrane's links
//   { interface: 'A|B', gate: name }  a gate's fraction open
// A point between two nodes reads the linear interpolation of the two, in its region; a point on a face
// (both regions' end node) reads the side region names, or with none the side where the quantity is (a species
// present on one side only; beside a metal, φ or its own carrier's c, which it has none of), and where both have it the one on the left. Where the two sides were read apart at any
// recorded time, by more than APART, read.sides() → warnings [{ code: 'record.face', … }] says which was read and
// what the other had; where they weren't (one material cut in two), there is nothing to choose and nothing said. A
// point past an end, or past the end of the region it names, by rounding alone (a sum of steps that comes out an ulp
// long) is that end. A species absent from
// the region read, a quantity of a neutral species' V, a point outside the device and an unknown key are refused by
// name; so is 1.x's numbered face (2.0 names a face 'A|B').
import { solutionParts, faceEntryKind } from './readout.js';
import { nearest } from './options.js';
import { fig, figLength, figVolts } from './plain-words.js';

const POINT = ['x', 'species', 'quantity', 'region'], FACE = ['interface', 'flux', 'gate'];
const QUANTITIES = ['c', 'mu', 'V', 'phi'];
// two sides of a face read apart: a part in 1e6 of a concentration, a microvolt of a voltage (0.1 J/mol of a μ̄)
const APART = { c: (a, b) => Math.abs(a - b) > 1e-6 * Math.max(Math.abs(a), Math.abs(b)), mu: (a, b) => Math.abs(a - b) > 0.1, V: (a, b) => Math.abs(a - b) > 1e-6, phi: (a, b) => Math.abs(a - b) > 1e-6 };
const ROUNDING = 1e-12; // (of the device's length)
const isObj = (v) => v !== null && typeof v === 'object' && !Array.isArray(v);

export function probeReader(model, probes, fail) {
  const need = (ok, message) => { if (!ok) fail(message); };
  need(Array.isArray(probes) && probes.length > 0, 'advance: record.probes is a list of probes, e.g. [{ x: 1e-6, species: \'K+\' }, { x: 0, quantity: \'phi\' }, { interface: \'A|B\', gate: \'m\' }]');
  const { spec, layout: L } = model, { grid, species, regions, faces } = spec;
  const speciesNames = species.map((sp) => sp.name), faceNames = faces.map((f) => f.name);
  const apart = new Map(); // (by probe: a face's two readings, the first time they were apart)
  const plan = probes.map((p, k) => {
    const path = `advance: record.probes[${k}]`;
    need(isObj(p), `${path} is an object: { x, species, quantity, region } or { interface, flux | gate }`);
    const face = Object.hasOwn(p, 'interface'), known = face ? FACE : POINT;
    // (1.x's numbered face first: its species key is 1.x's too)
    if (face && typeof p.interface === 'number') facePlan(p, path);
    for (const key of Object.keys(p)) {
      if (known.includes(key)) continue;
      const near = nearest(key, new Set(known));
      need(false, `${path}: ${JSON.stringify(key)} is not a probe's key${near ? `: did you mean ${near}?` : ''} (${face ? 'a face\'s probe takes interface and one of flux or gate' : 'a point\'s probe takes x, species, quantity and region'})`);
    }
    return face ? facePlan(p, path) : pointPlan(p, path, k);
  });
  function facePlan(p, path) {
    if (typeof p.interface === 'number') {
      const name = faceNames[p.interface] ?? faceNames[0] ?? 'A|B';
      const said = p.gate !== undefined ? `a gate there is { interface: '${name}', gate: '${p.gate}' }` : `a species' flux through it is { interface: '${name}', flux: '${p.species ?? p.flux ?? speciesNames[0]}' }`;
      need(false, `${path}.interface: a face is named in 2.0, '${name}' (1.x numbered them), and ${said}`);
    }
    const f = faceNames.indexOf(p.interface);
    need(f >= 0, `${path}.interface: no face ${JSON.stringify(p.interface)} (this device has ${faceNames.length ? faceNames.map((n) => `'${n}'`).join(', ') : 'none: one region'})`);
    const name = faceNames[f];
    need((p.flux === undefined) !== (p.gate === undefined), `${path}: a face's probe reads one of flux (a species' name) or gate (a gate's name)`);
    if (p.gate !== undefined) {
      const gates = (faces[f].gates ?? []).map((g) => g.name);
      need(gates.includes(p.gate), `${path}.gate: '${name}' has no gate ${JSON.stringify(p.gate)}${gates.length ? ` (it has ${gates.join(', ')})` : ' (it has none)'}`);
      return { read: (s) => s.faces.find((e) => e.name === name && e.kind === 'gate' && e.gate === p.gate).value };
    }
    // (the species whose flux solution() reports at the face, as readout.js faceReadouts sums it: its
    // ties of a species' level, a total through the face, per area of it, and a membrane's links, each
    // channel's rate already per area. The links were refused, "reports no flux", beside a result that
    // reported it, and a tie's total read as if per area where the cross-section isn't 1)
    const fc = L.faces.find((q) => q.index === f), tied = (fc?.unknowns ?? []).filter((e) => faceEntryKind(e) === 'flux').map((e) => speciesNames[e.species]);
    const linkOf = (ch) => { const m = /^link@(\d+):(\d+)$/.exec(ch.id); return m && +m[1] === f ? speciesNames[+m[2]] : null; };
    const links = L.channels.filter((ch) => linkOf(ch) === p.flux), reported = [...new Set([...tied, ...L.channels.map(linkOf).filter(Boolean)])];
    need(speciesNames.includes(p.flux), `${path}.flux: no species ${JSON.stringify(p.flux)} (this device has ${speciesNames.join(', ')})`);
    need(reported.includes(p.flux), `${path}.flux: '${name}' reports no flux of ${JSON.stringify(p.flux)} (it reports ${reported.length ? reported.join(', ') : 'none'})`);
    const A = grid.area[grid.regionEnd[f]];
    return {
      read: (s) => {
        const tie = tied.includes(p.flux) ? s.faces.find((e) => e.name === name && e.kind === 'flux' && e.species === p.flux).value / A : 0;
        if (!links.length) return tie;
        const rate = s.workspace.rate;
        let v = tie;
        for (const ch of links) v += rate[ch.index];
        return v;
      },
    };
  }
  function pointPlan(p, path, k) {
    const quantity = p.quantity ?? (p.species === undefined ? undefined : 'c');
    need(quantity === undefined || QUANTITIES.includes(quantity), `${path}.quantity is 'c' (mol/m³, the default), 'mu' (J/mol), 'V' (the species voltage, V) or 'phi' (φ, V), got ${JSON.stringify(p.quantity)}`);
    need(quantity !== undefined, `${path}: a point's probe reads a species (species: 'K+', its c by default) or φ (quantity: 'phi')`);
    let i = -1;
    if (quantity === 'phi') need(p.species === undefined, `${path}.species: φ is no species' quantity: leave species out`);
    else {
      need(p.species !== undefined, `${path}.species: '${quantity}' is a species' quantity: name it (species: '${speciesNames[0]}')`);
      i = speciesNames.indexOf(p.species);
      need(i >= 0, `${path}.species: no species ${JSON.stringify(p.species)} (this device has ${speciesNames.join(', ')})`);
      need(quantity !== 'V' || species[i].z !== 0, `${path}: '${p.species}' is neutral, so it has no voltage: read 'c' or 'mu'`);
    }
    const x = grid.x, last = x[grid.nNodes - 1];
    let at = typeof p.x === 'number' && p.x < 0 && p.x >= -ROUNDING * last ? 0 : p.x > last && p.x <= last * (1 + ROUNDING) ? last : p.x;
    need(typeof p.x === 'number' && at >= 0 && at <= last, `${path}.x (${typeof p.x === 'number' ? `${p.x} m` : JSON.stringify(p.x)}) is outside the device (0 to ${last} m)${typeof p.x === 'number' ? '' : ': a position in m'}`);
    const inside = (r) => at >= x[grid.regionStart[r]] && at <= x[grid.regionEnd[r]];
    const matOf = (r) => spec.materials[regions[r].material], present = (r) => i < 0 || !!matOf(r).present[i];
    // (a metal has no φ, and its carrier no concentration: NaN inside one, and at its face the other side's)
    const reads = (r) => !matOf(r).conductor || !(quantity === 'phi' || (quantity === 'c' && matOf(r).conductor.species === i));
    let r, other = -1;
    if (p.region !== undefined) {
      r = typeof p.region === 'string' ? regions.findIndex((reg) => reg.name === p.region) : -1;
      need(r >= 0, `${path}.region is a region's name (${regions.map((reg) => reg.name).join(', ')}), got ${JSON.stringify(p.region)}`);
      const [lo, hi] = [x[grid.regionStart[r]], x[grid.regionEnd[r]]];
      if (at < lo && at >= lo - ROUNDING * last) at = lo; else if (at > hi && at <= hi + ROUNDING * last) at = hi;
      need(inside(r), `${path}.x (${p.x} m) is outside region ${JSON.stringify(p.region)}`);
    } else {
      // (a face written as its own number, an ulp off the sum of the lengths before it, is the face)
      for (const g of grid.regionStart) if (Math.abs(x[g] - at) <= ROUNDING * last) at = x[g];
      const sides = regions.flatMap((_, q) => (inside(q) ? [q] : [])), has = sides.filter(present), read = has.filter(reads), able = read.length ? read : has.slice(0, 1);
      r = able[0] ?? sides[0];
      other = able[1] ?? -1;
    }
    need(present(r), `${path}: '${p.species}' is absent from region ${JSON.stringify(regions[r].name)}, so there's nothing to read at x = ${p.x} m`);
    const g0 = grid.regionStart[r], g1 = grid.regionEnd[r];
    let g = g0;
    while (g + 1 < g1 && x[g + 1] < at) g++;
    const w = x[g + 1] > x[g] ? (at - x[g]) / (x[g + 1] - x[g]) : 0;
    const of = (s) => (quantity === 'phi' ? s.phi : s[quantity][p.species]);
    // (a node itself reads its value exactly: 0·NaN beside it would be NaN)
    const side = (v) => (w === 0 ? v[g] : w === 1 ? v[g + 1] : (1 - w) * v[g] + w * v[g + 1]);
    if (other < 0) return { read: (s) => side(of(s)) };
    const far = grid.regionStart[other]; // (the right side's first node)
    return { read: (s) => {
      const v = of(s), here = side(v), there = v[far];
      if (!apart.has(k) && APART[quantity](here, there)) apart.set(k, { x: at, quantity, species: p.species, here, there, regions: [regions[r].name, regions[other].name] });
      return here;
    } };
  }
  // (the parts a probe reads, each made when first read: readout.js solutionParts)
  const read = (state) => {
    const s = solutionParts(model, state);
    return plan.map((q) => q.read(s));
  };
  read.sides = () => [...apart].map(([k, { x, quantity, species: name, here, there, regions: [a, b] }]) => {
    const what = quantity === 'phi' ? 'φ' : quantity === 'c' ? name : quantity === 'V' ? `${name}'s voltage` : `${name}'s μ̄`, unit = quantity === 'c' ? 'mol/m³' : 'J/mol';
    const [here3, there3] = quantity === 'V' || quantity === 'phi' ? [figVolts(here), figVolts(there)] : [`${fig(here, 3)} ${unit}`, `${fig(there, 3)} ${unit}`];
    return { code: 'record.face', where: `record.probes[${k}]`, probe: k, message: `${what} is read at ${figLength(x)}, right on the boundary of '${a}' and '${b}', where its two sides differ: ${here3} in '${a}', the side shown, and ${there3} in '${b}'.`,
      fix: `Name the side in the probe: region: '${b}' reads the other one, region: '${a}' this one, and then nothing is said.`,
      detail: `record.probes[${k}] at x = ${x} m names no region, and both sides of the face have the quantity: the left one is read (${here} against ${there} where they first differed)` };
  });
  return read;
}
