// covers: what the random devices draw, by law and by field, and so what they don't: where the next bug nobody's fuzzer can see would sit. Every constitutive law src/ exports,
// and every field of a definition (src/types.js), with how many cases of each list of families compile with it: bench/families.js's six and its wider ones, bench/carry.js's own.
//
//   npm run covers                 60 cases a family (--n)
//   npm run covers -- --gaps       only what no family draws
import { compile } from '../src/index.js';
import { ownerOf } from '../src/api.js';
import { families as six, wider, rng, hash } from './families.js';
import * as carry from './carry.js';

const argv = process.argv.slice(2), n = argv.includes('--n') ? +argv[argv.indexOf('--n') + 1] : 60;
// a definition's fields by the typedef that has them, '*' a name of the device's own
const FIELDS = {
  materials: ['epsr', 'species/*/D', 'species/*/mu0', 'species/*/cRef', 'species/*/band', 'mu0T', 'statistics: ideal', 'statistics: fermi-dirac', 'statistics: fermi-dirac order 0', 'statistics: lattice', 'statistics: redlich-kister', 'statistics: debye-huckel', 'maxwellStefan/closure/total', 'maxwellStefan/closure/volumes', 'maxwellStefan/closure/solvent', 'conductor', 'inserted/*/g', 'inserted/*/ocv', 'inserted/*/ocv/z', 'inserted/*/ocv/muRef'],
  regions: ['c0/*', 'c0/* (a profile)', 'fixedCharge', 'fixedCharge (a profile)', 'donors', 'donors (a profile)', 'acceptors', 'acceptors (a profile)', 'grade/species/*/mu0', 'grade/species/*/cRef', 'grade/species/*/D', 'grade/epsr', 'velocity', 'mixing', 'grid'],
  interfaces: ['capacitance/C', 'capacitance/zeroCharge', 'capacitance/zeroCharge/vs', 'diffuse', 'inner/*', 'gates/*', 'gating', 'species/*: equilibrium', 'species/*: blocked', 'species/*: conductance', 'species/*: permeability', 'reactions/k0', 'reactions/alpha', 'reactions/lambda', 'reactions/saturating', 'reactions/srh', 'reactions/fixed', 'reactions/bare', 'phi: uncharged', 'dipole', 'step', 'planes', 'gaps', 'surface/*', 'sheetCharge'],
  contacts: ['V', 'I', 'R', 'terminal', 'species/*: equilibrium', 'species/*: blocked', 'species/*: conductance', 'species/*: exchange', 'species/*: velocity', 'phi: bulk', 'phi: uncharged', 'phi: pinned', 'phi: pinned neutral', 'capacitance/C', 'bath/c', 'bath/reference: a species', 'bath/reference: phi', 'bath/reference: an electrode', 'bath/offset', 'bath/sealed'],
  ports: ['window', 'area', 'V', 'I', 'R', 'capacitance/C', 'reactions/k0', 'reactions/lambda', 'reactions/saturating', 'reactions/bare', 'reactions/fixed', 'species/*: equilibrium', 'species/*: conductance', 'species/*: exchange', 'surface/*', 'gates/*', 'bath/c'],
  bulkReactions: ['kf/*', 'srh/*', 'srh/*/n1', 'auger/*', 'fixed'],
  light: ['flux', 'rate', 'from', 'to', 'toward', 'makes'],
  geometry: ['cylindrical', 'spherical', 'r0: 0', 'area'],
};
const LINK = (x) => (typeof x === 'string' ? x : x?.type), profile = (v) => v && typeof v === 'object' && Array.isArray(v.x);
function fieldsOf(def) {
  const out = new Set(), see = (section, field) => out.add(`${section}/${field}`), each = (x) => Object.values(x ?? {}).filter((v) => v !== undefined);
  for (const m of each(def.materials)) {
    for (const k of ['epsr', 'mu0T', 'conductor']) if (m[k] !== undefined) see('materials', k);
    for (const s of each(m.species)) for (const k of ['D', 'mu0', 'cRef', 'band']) if (s[k] !== undefined) see('materials', `species/*/${k}`);
    for (const s of m.statistics ?? []) { see('materials', `statistics: ${s.type}`); if (s.order === 0) see('materials', 'statistics: fermi-dirac order 0'); }
    for (const k of ['total', 'volumes', 'solvent']) if (m.maxwellStefan?.closure?.[k] !== undefined) see('materials', `maxwellStefan/closure/${k}`);
    for (const s of each(m.inserted)) { see('materials', `inserted/*/${s.ocv ? 'ocv' : 'g'}`); for (const k of ['z', 'muRef']) if (s.ocv?.[k] !== undefined) see('materials', `inserted/*/ocv/${k}`); }
  }
  for (const q of def.regions) {
    for (const c of each(q.c0)) see('regions', profile(c) ? 'c0/* (a profile)' : 'c0/*');
    for (const k of ['fixedCharge', 'donors', 'acceptors']) if (q[k]) see('regions', profile(q[k]) ? `${k} (a profile)` : k);
    for (const k of ['velocity', 'mixing', 'grid']) if (q[k]) see('regions', k);
    for (const g of each(q.grade?.species)) for (const k of Object.keys(g)) see('regions', `grade/species/*/${k}`);
    if (q.grade?.epsr !== undefined) see('regions', 'grade/epsr');
  }
  const faces = (section, list) => {
    for (const f of each(list)) {
      for (const k of ['diffuse', 'gating', 'dipole', 'step', 'planes', 'gaps', 'sheetCharge', 'V', 'I', 'R', 'terminal', 'window', 'area']) if (f[k] !== undefined) see(section, k);
      for (const k of ['inner', 'gates', 'surface']) if (f[k]) see(section, `${k}/*`);
      if (f.capacitance) { see(section, 'capacitance/C'); if (f.capacitance.zeroCharge !== undefined) see(section, typeof f.capacitance.zeroCharge === 'object' ? 'capacitance/zeroCharge/vs' : 'capacitance/zeroCharge'); }
      for (const l of each(f.species)) see(section, `species/*: ${LINK(l)}`);
      for (const rx of f.reactions ?? []) for (const k of ['k0', 'alpha', 'lambda', 'saturating', 'srh', 'fixed', 'bare']) if (rx[k] !== undefined) see(section, `reactions/${k}`);
      if (f.phi) see(section, `phi: ${LINK(f.phi)}${f.phi.zeroCharge === 'neutral' ? ' neutral' : ''}`);
      if (f.bath) { see(section, 'bath/c'); const ref = f.bath.reference; see(section, `bath/reference: ${ref === 'phi' ? 'phi' : typeof ref === 'object' ? 'an electrode' : 'a species'}`); for (const k of ['offset', 'sealed']) if (f.bath[k] !== undefined && f.bath[k].length !== 0) see(section, `bath/${k}`); }
    }
  };
  faces('interfaces', def.interfaces); faces('contacts', def.contacts); faces('ports', def.ports);
  for (const q of def.bulkReactions ?? []) { for (const k of ['kf', 'srh', 'auger']) if (q[k]) see('bulkReactions', `${k}/*`); if (each(q.srh).some((v) => v.n1 !== undefined)) see('bulkReactions', 'srh/*/n1'); if (q.fixed) see('bulkReactions', 'fixed'); }
  for (const l of each(def.light)) for (const k of FIELDS.light) if (l[k] !== undefined) see('light', k);
  const g = def.geometry;
  if (g) { if (g.area) see('geometry', 'area'); const type = typeof g === 'string' ? g : g.type; if (type) see('geometry', type); if (g.r0 === 0) see('geometry', 'r0: 0'); }
  return out;
}

const lists = { six: Object.entries(six).map(([f, make]) => [f, (k) => make(rng(hash(f) + k)).def]), wider: Object.entries(wider).map(([f, make]) => [f, (k) => make(rng(hash(f) + k)).def]), carry: Object.entries(carry.families).map(([f, make]) => [f, (k) => { const s = make(carry.rng(carry.hash(f) + k)); s.x0 = s.regions.reduce((v, q) => v + q.L, 0); return carry.define(s); }]) };
const seen = new Map(), count = (what, list) => { if (!seen.has(what)) seen.set(what, {}); const q = seen.get(what); q[list] = (q[list] ?? 0) + 1; };
for (const [list, makes] of Object.entries(lists)) for (const [, make] of makes) for (let k = 0; k < n; k++) {
  let dev;
  try { dev = compile(make(k)); } catch { continue; }
  for (const f of fieldsOf(dev.definition)) count(f, list);
  const L = ownerOf(dev.advance({ by: 0, promise: false }))?.model?.layout;
  for (const name of new Set([...(L?.channels ?? []), ...(L?.stores ?? [])].map((c) => c.law?.name).filter(Boolean))) count(`law ${name}`, list);
}
const laws = [];
for (const file of ['constitutive', 'statistics', 'adsorption', 'host', 'stefan', 'diffuse', 'draw']) for (const v of Object.values(await import(`../src/${file}.js`))) if (typeof v?.value === 'function' && typeof v.name === 'string') laws.push(v.name);
laws.push('gated-', 'concentrations-', 'sited-', 'vacant-');
const drawn = (law) => { const all = {}; for (const [what, q] of seen) if (what.startsWith('law ') && (what === `law ${law}` || what.endsWith(`-${law}`) || (law.endsWith('-') && what.startsWith(`law ${law}`)) || what.includes(`-${law}-`))) for (const [list, v] of Object.entries(q)) all[list] = (all[list] ?? 0) + v; return all; };
const rows = [...new Set(laws)].map((law) => [`law ${law}`, drawn(law)]);
for (const [section, fields] of Object.entries(FIELDS)) for (const f of fields) rows.push([`${section}/${f}`, seen.get(`${section}/${f}`) ?? {}]);
const size = Object.fromEntries(Object.entries(lists).map(([list, makes]) => [list, makes.length * n])), show = argv.includes('--gaps') ? rows.filter(([, q]) => !Object.values(q).some(Boolean)) : rows;
console.log(`${'drawn by how many of'.padEnd(46)}${Object.entries(size).map(([list, v]) => `${list} (${v})`.padStart(14)).join('')}`);
for (const [what, q] of show) console.log(`${what.padEnd(46)}${Object.keys(lists).map((list) => String(q[list] ?? '·').padStart(14)).join('')}`);
console.log(`\n${rows.filter(([, q]) => !Object.values(q).some(Boolean)).length} of ${rows.length} drawn by none`);
