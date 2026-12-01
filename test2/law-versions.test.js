// A model's key (compile.js) counts each library law by its name and version, not its source: an edit
// that moves no number keeps every saved state its model's, and one that moves a law's values must
// bump its version, or a state saved before it would be read as this model's. This guard holds that:
// each law the devices below reach is evaluated (value and slopes) with the params of the first
// channel or store that uses it, at fixed probe inputs from −30 to 30, to 10 significant digits, and
// compared with test2/fixtures/law-fingerprints.json, keyed by name@version. A law whose values moved
// fails, asking for a version bump (then DRIFTLET_SAVE_LAWS=1 re-saves the table); a probe whose
// params moved (its fixture changed) can't be judged, and fails asking for a re-save after checking.
// It prints what it covered: the laws judged of those reached, and every versioned law the devices
// don't reach (unjudged, not a pass).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { compile } from '../src2/compile.js';
import { GAS_CONSTANT, FARADAY as F, AVOGADRO } from '../src2/constants.js';
import * as ef from './electrode-fixtures.js';
import * as fx from './slice-fixtures.js';
import * as pr from './port-rest-fixtures.js';
import * as rf from './recombination-fixtures.js';
import * as df from './draw-fixtures.js';
import * as hf from './host-fixtures.js';
import * as inf from './inner-fixtures.js';
import * as mf from './marcus-fixtures.js';
import * as sf from './surface-fixtures.js';
import * as constitutive from '../src2/constitutive.js';
import * as statistics from '../src2/statistics.js';
import * as adsorption from '../src2/adsorption.js';
import * as stefan from '../src2/stefan.js';
import * as diffuse from '../src2/diffuse.js';
import * as draw from '../src2/draw.js';
import * as host from '../src2/host.js';

const TABLE = new URL('./fixtures/law-fingerprints.json', import.meta.url);
const RT = GAS_CONSTANT * 298.15, NC = 2.8e25 / AVOGADRO, NV = 2.65e25 / AVOGADRO;
const hold = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' };
function devices() {
  return {
    fe: ef.feSpec(), diode: fx.diode(), cable: pr.cable(), her: pr.her(), laviron: pr.laviron({ k0: 1 }),
    recombination: rf.slab({ reactions: [rf.rx.srh(), rf.rx.auger(), rf.rx.radiative()] }).def,
    dip: df.dipCell(0.1), host: hf.slab(), hostTable: tabledHost(),
    mhcDrawn: mf.feCell({ lambda: mf.eV(0.5) }, 0.9), mhcResolved: mf.feCell({ lambda: mf.eV(0.5) }, -0.3, { analytic: false }), mhcSites: mf.onBare({ lambda: mf.eV(0.7) }),
    faceSurfaceBV: sf.bareCell({ alpha: 0.4 }, 1e-5), faceSurfaceMHC: sf.tethered(0.1, { lambda: sf.eV(0.85) }), faceSurfaceResolved: sf.tethered(0.1, { lambda: sf.eV(0.85) }, { analytic: false }), adsorbed: inf.bathCell(0.1, { ads: { species: 'Cl-', mu0: -6000, sites: 1e-6, g: 2, k: 1e-3 } }),
    flow: { T: 298.15, species: [{ name: 'X', z: 0, cRef: 1000 }], materials: { w: { epsr: 0, species: { X: { D: 1e-9, mu0: 0 } } } },
      regions: [{ name: 'w', material: 'w', length: 1e-4, c0: { X: 0.5 }, velocity: 1e-5, mixing: 1e-10 }],
      contacts: { left: { species: { X: { type: 'equilibrium', mu: RT * Math.log(1e-3) } } }, right: { species: { X: { type: 'equilibrium', mu: RT * Math.log(1e-4) } } } }, grid: { hmin: 1e-6, hmax: 5e-6 } },
    // (a two-state law: a uniporter S(left) = S(right) between two baths, test2/saturating.test.js's)
    saturating: { T: 298.15, species: [{ name: 'S', z: 0, cRef: 1 }], materials: { w: { epsr: 0, species: { S: { D: 1e-9, mu0: 0 } } } },
      regions: [{ name: 'a', material: 'w', length: 1e-5 }, { name: 'b', material: 'w', length: 1e-5 }],
      interfaces: { 'a|b': { species: { S: 'blocked' }, reactions: [{ equation: 'S(left) = S(right)', saturating: { vmax: 1e-6, K: { S: 1 }, vmaxReverse: 3e-7 } }] } },
      contacts: { left: { species: { S: { type: 'equilibrium', mu: RT * Math.log(2) } } }, right: { species: { S: { type: 'equilibrium', mu: RT * Math.log(0.5) } } } }, grid: { hmin: 1e-6, hmax: 1e-6 } },
    fermiDirac: { T: 300, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
      materials: { si: { epsr: 11.7, species: { 'e-': { D: 3.6e-3, mu0: 0, cRef: NC }, 'h+': { D: 1.2e-3, mu0: 1.12 * F, cRef: NV } }, statistics: [{ type: 'fermi-dirac', species: ['e-', 'h+'] }] } },
      regions: [{ material: 'si', length: 2e-7, fixedCharge: F * 5 * NC }, { material: 'si', length: 2e-7, fixedCharge: F * 0.01 * NC }], interfaces: [{ dipole: 0 }],
      bulkReactions: [{ equation: 'e- + h+ = 0', srh: { si: { tauN: 1e-6, tauP: 1e-6 } } }, { equation: 'e- + h+ = 0', kf: { si: 1e-3 } }],
      contacts: { left: hold, right: hold }, grid: { hmin: 1e-9, hmax: 2e-8 } },
    stefan: { T: 298.15, species: ['A', 'B'].map((name) => ({ name, z: 0, cRef: 1 })),
      materials: { gas: { epsr: 0, species: { A: { mu0: 0 }, B: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { A: 0.025, B: 0.025 } }, D: { 'A|B': 1e-5 } } } },
      regions: [{ name: 'tube', material: 'gas', length: 1e-2, c0: { A: 20, B: 20 } }],
      contacts: { left: { species: { A: { type: 'equilibrium', mu: RT * Math.log(30) } } }, right: { species: { A: { type: 'equilibrium', mu: RT * Math.log(10) }, B: { type: 'equilibrium', mu: RT * Math.log(30) } } } }, grid: { hmin: 1e-3, hmax: 1e-3 } },
  };
}
// (a host on an OCV table, ocv.js: the slab's Li on a curve with a residual of θ + 0.4·sin(πθ))
function tabledHost() {
  const def = hf.slab(), { g, ...Li } = def.materials.host.inserted.Li, x = Array.from({ length: 19 }, (_, k) => 0.05 * (k + 1));
  def.materials.host.inserted.Li = { ...Li, ocv: { x, E: x.map((t) => (-RT * (Math.log(t / (1 - t)) + t + 0.4 * Math.sin(Math.PI * t))) / F) } };
  return def;
}
const hash = (text) => { let h = 0x811c9dc5; for (let k = 0; k < text.length; k++) h = Math.imul(h ^ text.charCodeAt(k), 0x01000193) >>> 0; return h.toString(16).padStart(8, '0'); };
const LEVELS = [-30, -3, -0.4, -1e-7, 1e-7, 0.5, 4, 30];
function fingerprint(law, params, n) {
  const out = [], slope = new Float64Array(Math.max(n, 1) + 8);
  for (const c of LEVELS) {
    const x = Float64Array.from({ length: n }, (_, j) => c * (1 + 0.37 * j));
    slope.fill(0);
    let v;
    try { v = law.value(params, x, slope); } catch (e) { out.push(`throws ${e.message}`); continue; }
    out.push([v, ...slope.subarray(0, n)].map((y) => (Number.isFinite(y) ? y.toPrecision(10) : String(y))).join(','));
  }
  return hash(out.join(';'));
}

test('each library law\'s values are its version\'s: fingerprints on fixed probes against the table, name@version', () => {
  const reached = new Map();
  for (const [device, def] of Object.entries(devices())) {
    for (const rec of compile(def).records) {
      for (const c of [...(rec.channels ?? []), ...(rec.stores ?? [])]) {
        if (!c.law) continue;
        assert.ok(c.law.version !== undefined, `${device}: the library law '${c.law.name}' states no version, so a model's key counts it by its source`);
        const tag = `${c.law.name}@${c.law.version}`;
        if (!reached.has(tag)) reached.set(tag, { device, params: hash(Array.from(c.params ?? [], (y) => y.toPrecision(17)).join(',')), values: fingerprint(c.law, c.params, c.inputs.length) });
      }
    }
  }
  const save = process.env.DRIFTLET_SAVE_LAWS === '1';
  let table = {};
  try { table = JSON.parse(readFileSync(TABLE, 'utf8')); } catch { assert.ok(save, 'no fingerprint table: DRIFTLET_SAVE_LAWS=1 writes test2/fixtures/law-fingerprints.json'); }
  if (save) writeFileSync(TABLE, `${JSON.stringify(Object.fromEntries([...reached].sort()), null, 1)}\n`);
  const moved = [], unjudged = [];
  for (const [tag, f] of reached) {
    const t = table[tag];
    if (!t || t.params !== f.params) unjudged.push(`${tag} (${t ? `its probe's params moved in ${f.device}` : 'new'})`);
    else if (t.values !== f.values) moved.push(tag);
  }
  // the versioned laws exported by the library's modules that no device here reaches
  const exported = [constitutive, statistics, adsorption, stefan, diffuse, draw, host].flatMap((m) => Object.values(m)).filter((v) => v && typeof v === 'object' && typeof v.value === 'function' && v.version !== undefined);
  // (one reached only inside a wrapper, concentrations-srh-statistics@1.1, is judged through it: the
  // wrapper's version carries its base's)
  const unreached = [...new Set(exported.map((l) => `${l.name}@${l.version}`))].filter((t) => !reached.has(t)).map((t) => ([...reached.keys()].some((r) => r.includes(`-${t.split('@')[0]}@`)) ? `${t} (through a wrapper)` : t));
  console.log(`law fingerprints: ${reached.size - unjudged.length} of ${reached.size} reached laws judged, ${moved.length} moved; unjudged: ${unjudged.join(', ') || 'none'}; versioned but unreached (unjudged): ${unreached.join(', ') || 'none'}`);
  assert.deepEqual(moved, [], `these laws' values moved but not their versions: bump each one's version (src2), so a state saved before is foreign, then DRIFTLET_SAVE_LAWS=1 re-saves the table`);
  assert.deepEqual(unjudged, [], 'laws new to the table, or whose probe params moved: check no law\'s values moved, then DRIFTLET_SAVE_LAWS=1 re-saves the table');
});

// The key itself: a library law counts by name@version, so one law's source edited without a number
// moving leaves every key alone, and its version bumped moves the key of every model using it; a law
// with no version (a user's, through compile's records option) still counts by its source.
test('a model\'s key: a library law by its name and version, a law without one by its source', () => {
  const def = fx.diode(), key = compile(def).key;
  const sg = constitutive.sg;
  const swap = (law) => (recs) => recs.map((r) => ({ ...r, channels: (r.channels ?? []).map((c) => (c.law === sg ? { ...c, law } : c)) }));
  // the same law, its functions rewritten (a refactor): the key doesn't move
  const refactored = Object.freeze({ ...sg, value(p, x, s) { return sg.value(p, x, s); } });
  assert.equal(compile(def, { records: swap(refactored) }).key, compile(def, { records: swap(sg) }).key, 'a refactor keeps the key');
  assert.equal(compile(def, { records: swap(sg) }).key, key, 'the same records, the same key');
  // its version bumped: the key moves
  assert.notEqual(compile(def, { records: swap(Object.freeze({ ...sg, version: 2 })) }).key, compile(def, { records: swap(sg) }).key, 'a bumped version moves the key');
  // no version: by its source, so two codes under one name are two keys
  const { version: _v, ...bare } = sg;
  const a = Object.freeze({ ...bare, value(p, x, s) { return sg.value(p, x, s); } }), b = Object.freeze({ ...bare, value(p, x, s) { return 2 * sg.value(p, x, s); } });
  assert.notEqual(compile(def, { records: swap(a) }).key, compile(def, { records: swap(b) }).key, 'an unversioned law counts by its source');
});
