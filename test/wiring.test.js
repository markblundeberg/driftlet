// Every rate law's kinetic prefactor reads concentrations, wherever features.js wires it (docs/
// internals.md "Bulk reactions and recombination"; statistics.js inConcentrations): a bulk reaction, SRH and
// Auger, Butler–Volmer at a resolved face, drawn across an analytic layer, and through a port's
// window (its surface's sites too), an adsorbate's exchange at an inner plane, and a membrane's
// permeability (GHK at the planes' concentrations, device.md). Each device puts its participants
// under a model (a lattice, Debye–Hückel, Redlich–Kister, Fermi–Dirac), sets random states by hand
// (no solve), and reads each channel's rate from the assembler against its documented law at the
// stores' concentrations: the store reads the model, which is what a prefactor must read; the
// affinity is the channel's own, −Σν·η (layout checks it at compile). Every species channel with a
// law in these devices is judged or named exempt (transport, and links whose rate reads no
// concentration), so a new kind in them fails here until it has a law to meet. (The review of 30
// Nov's ports and seams found three reading activities, an adsorbate's exchange 14.8× under a
// lattice, a drawn participant 5×, a permeability up to 1.7e4×; its mpmath judge, wiring.py, is
// ~/.cache/driftlet-claude/2.0/ports-seams-fixes/wiring.)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/compile.js';
import { evaluate, workspace, affine } from '../src/assemble.js';
import { GAS_CONSTANT as Rg } from '../src/constants.js';
import { metal, held } from './electrode-fixtures.js';
import { bathCell } from './inner-fixtures.js';
import { pore } from './port-fixtures.js';
import { her } from './port-rest-fixtures.js';

const T = 298.15, RT = Rg * T;
function rng(seed) { let a = seed >>> 0; return () => { a = (a + 0x6d2b79f5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
const B = (x) => (Math.abs(x) < 1e-12 ? 1 - x / 2 : x / Math.expm1(x));

// One device: random states (every φ̂ and level; each node species' ζ drawn by zeta(name, rand), its
// level ζ + zφ̂ + μ°/RT; a diffuse layer's plane at its edge's φ̂, so nothing is drawn across it),
// each species channel with a law judged by the first judge whose pattern matches its id (or exempt).
function check(label, def, { judges, exempt, zeta, trials = 8, seed = 1, extra = () => undefined }) {
  const m = compile(def), L = m.layout, sp = m.spec, ws = workspace(m), acc = new Float64Array(2), rand = rng(seed);
  const names = sp.species.map((s) => s.name), idx = (n) => names.indexOf(n), V = m.driveSample({});
  const matAt = (g) => sp.materials[sp.regions[sp.grid.nodeRegion[g]].material];
  const channels = L.channels.filter((c) => c.carries === 'species' && c.law);
  const unjudged = channels.filter((c) => !judges.some(([re]) => re.test(c.id)) && !exempt.some((re) => re.test(c.id)));
  assert.deepEqual(unjudged.map((c) => `${c.id} (${c.law.name})`), [], `${label}: channels no judge covers`);
  let judged = 0;
  for (let t = 0; t < trials; t++) {
    const u = new Float64Array(L.n), uLo = new Float64Array(L.n), phi = new Map();
    const phiAt = (g) => { if (!phi.has(g)) phi.set(g, 6 * rand() - 3); return phi.get(g); };
    for (const [k, s] of L.slotOf) {
      let h;
      if ((h = /^phi@(\d+)$/.exec(k))) u[s] = phiAt(+h[1]);
      else if ((h = /^eta@(\d+):(\d+)$/.exec(k))) {
        const g = +h[1], i = +h[2], mat = matAt(g);
        u[s] = mat.conductor ? 4 * rand() - 2 : zeta(names[i], rand) + sp.species[i].z * (mat.phiFree ? 0 : phiAt(g)) + mat.mu0[i] / RT;
      } else if ((h = /^plane@(\d+):\w+$/.exec(k))) u[s] = NaN; // (set below, at its edge's φ̂)
      else u[s] = extra(k, rand) ?? 4 * rand() - 2;
    }
    for (const [k, s] of L.slotOf) if (Number.isNaN(u[s])) { const f = +/^plane@(\d+)/.exec(k)[1], E = sp.grid.regionStart[f + 1]; u[s] = phiAt(E); }
    m.terminals.forEach((_, q) => { V[q] = 2 * rand() - 1; });
    evaluate(m, u, uLo, V, ws);
    const amountOf = (id) => { const st = L.stores.find((x) => x.id === id); assert.ok(st, `${label}: no store ${id}`); return ws.amount[st.index] / st.measure; };
    const ctx = {
      c: (g, n) => amountOf(`amount@${g}:${idx(n)}`), // mol/m³, the model's
      zeta: (g, n) => { const i = idx(n), mat = matAt(g); assert.ok(L.slotOf.has(`eta@${g}:${i}`), `${label}: ${n} is held at node ${g}`); return u[L.slotOf.get(`eta@${g}:${i}`)] - sp.species[i].z * (mat.phiFree ? 0 : u[L.slotOf.get(`phi@${g}`)]) - mat.mu0[i] / RT; },
      level: (k) => u[L.slotOf.get(k)], vol: (g) => sp.grid.vol[g], m, u,
    };
    for (const c of channels) {
      const j = judges.find(([re]) => re.test(c.id));
      if (!j) continue;
      // (a channel on a contact's held box, its levels the drive's, isn't sampled: skipped)
      if (c.readback.length && !c.rows.length) continue;
      const A = affine(c.A, u, uLo, V, acc), want = j[1](c, A, ctx), got = ws.rate[c.index];
      assert.ok(Number.isFinite(want) && Math.abs(got - want) <= 1e-11 * Math.abs(want) + 1e-300, `${label} ${c.id}, trial ${t}: rate ${got}, documented ${want} (ratio ${got / want}), A ${A}`);
      judged++;
    }
  }
  return judged;
}
const bv = (k0, alpha, A, terms) => terms.reduce((f, [x, nu]) => f * x ** (nu < 0 ? -nu * (1 - alpha) : nu * alpha), k0) * (Math.exp(alpha * A) - Math.exp(-(1 - alpha) * A));
const lattice = (species, cMax) => ({ type: 'lattice', species, cMax });
const dh = (species, a = 4e-10) => ({ type: 'debye-huckel', species, epsr: 78.3, a });

test('every prefactor reads concentrations: bulk mass action, SRH and Auger, Butler–Volmer at a face, drawn, and in a port, an adsorbate, a permeability, under each model', () => {
  let n = 0;
  // bulk mass action: neutral species on a lattice (A + B = C), ions under Debye–Hückel (H⁺ + A⁻ = HA)
  {
    const def = {
      T, species: ['A', 'B', 'C', 'D'].map((name) => ({ name, z: 0, cRef: 1000 })),
      materials: { w: { epsr: 0, species: { A: { D: 1e-9, mu0: 0 }, B: { D: 1e-9, mu0: 1.5 * RT }, C: { D: 1e-9, mu0: -2 * RT }, D: { D: 1e-9, mu0: 0 } }, statistics: [lattice(['A', 'B', 'C'], 3000)] } },
      regions: [{ material: 'w', length: 1e-6, c0: { A: 100, B: 100, C: 100, D: 100 }, grid: { hmin: 2e-7, hmax: 2e-7 } }], contacts: { left: {}, right: {} },
      bulkReactions: [{ equation: 'A + B = C', kf: { w: 1e3 } }, { equation: '2 A = B + D', kf: { w: 2e2 } }],
    };
    const kf = [1e3, 2e2], reactants = [[['A', 1], ['B', 1]], [['A', 2]]];
    n += check('lattice bulk', def, {
      zeta: (s, r) => 10 * r() - 6, exempt: [/^sg@/],
      judges: [[/^rx\d+@/, (c, A, x) => { const [, q, g] = /^rx(\d+)@(\d+)$/.exec(c.id).map(Number); return reactants[q].reduce((f, [s, p]) => f * x.c(g, s) ** p, kf[q] * x.vol(g)) * -Math.expm1(-A); }]],
    });
    const ions = { T, species: [{ name: 'H+', z: 1, cRef: 1000 }, { name: 'A-', z: -1, cRef: 1000 }, { name: 'HA', z: 0, cRef: 1000 }],
      materials: { w: { epsr: 0, species: { 'H+': { D: 1e-9, mu0: 0 }, 'A-': { D: 1e-9, mu0: 0 }, HA: { D: 1e-9, mu0: -3 * RT } }, statistics: [dh(['H+', 'A-'])] } },
      regions: [{ material: 'w', length: 1e-6, c0: { 'H+': 100, 'A-': 100, HA: 5 }, grid: { hmin: 2e-7, hmax: 2e-7 } }],
      contacts: { left: { terminal: 'A-', phi: 'bulk', V: 0, species: { 'H+': { type: 'equilibrium', offset: 0 }, 'A-': { type: 'equilibrium', offset: 0 } } }, right: {} },
      bulkReactions: [{ equation: 'H+ + A- = HA', kf: { w: 1e2 } }] };
    n += check('Debye–Hückel bulk', ions, {
      zeta: (s, r) => (s === 'HA' ? 6 * r() - 5 : Math.log(0.02 + 0.5 * r())), exempt: [/^sg@/],
      judges: [[/^rx0@/, (c, A, x) => { const g = +/@(\d+)$/.exec(c.id)[1]; return 1e2 * x.vol(g) * x.c(g, 'H+') * x.c(g, 'A-') * -Math.expm1(-A); }]],
    });
  }
  // a semiconductor under Fermi–Dirac: radiative, SRH (n₁ = n_i), Auger
  {
    const Nc = 47.49, Nv = 51.48, Eg = 5, k = 1e7, tauN = 1e-6, tauP = 3e-6, Cn = 1e-7, Cp = 3.6e-8;
    const hold = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' };
    const def = { T, species: [{ name: 'e-', z: -1, cRef: Nc }, { name: 'h+', z: 1, cRef: Nv }],
      materials: { Si: { epsr: 11.7, species: { 'e-': { D: 1e-2, mu0: 0 }, 'h+': { D: 1e-3, mu0: Eg * RT } }, statistics: [{ type: 'fermi-dirac', species: ['e-', 'h+'] }] } },
      regions: [{ material: 'Si', length: 1e-7, fixedCharge: 0, grid: { hmin: 2e-8, hmax: 2e-8 } }], contacts: { left: hold, right: hold },
      bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: k } }, { equation: 'e- + h+ = 0', srh: { Si: { tauN, tauP } } }, { equation: 'e- + h+ = 0', auger: { Si: { Cn, Cp } } }] };
    const ni2 = Nc * Nv * Math.exp(-Eg), n1 = Math.sqrt(ni2), p1 = ni2 / n1;
    const np = (c, x) => { const g = +/@(\d+)$/.exec(c.id)[1]; return { g, n: x.c(g, 'e-'), p: x.c(g, 'h+') }; };
    n += check('Fermi–Dirac', def, {
      zeta: (s, r) => 16 * r() - 8, exempt: [/^sg@/],
      judges: [
        [/^rx0@/, (c, A, x) => { const { g, n: e, p } = np(c, x); return k * x.vol(g) * e * p * -Math.expm1(-A); }],
        // γ = (c/c_ref)/e^ζ scales SRH's emission terms (constitutive.js srhStat)
        [/^rx1@/, (c, A, x) => { const { g, n: e, p } = np(c, x), gn = e / Nc / Math.exp(x.zeta(g, 'e-')), gp = p / Nv / Math.exp(x.zeta(g, 'h+')); return (x.vol(g) * e * p * -Math.expm1(-A)) / (tauP * (e + gn * n1) + tauN * (p + gp * p1)); }],
        [/^rx2@/, (c, A, x) => { const { g, n: e, p } = np(c, x); return x.vol(g) * (Cn * e + Cp * p) * e * p * -Math.expm1(-A); }],
      ],
    });
  }
  // Butler–Volmer at a resolved face (Fe³⁺/Fe²⁺ on a lattice), and at an analytic layer's plane with
  // its neutral participant on a lattice or Redlich–Kister sites (the plane at the edge's φ̂: nothing drawn)
  {
    const ions = { 'Fe3+': 3, 'Fe2+': 2, 'Na+': 1, 'Cl-': -1 };
    const def = { T, species: [...Object.entries(ions).map(([name, z]) => ({ name, z, cRef: 1000 })), { name: 'e-', z: -1 }],
      materials: { water: { epsr: 78.4, species: Object.fromEntries(Object.keys(ions).map((s) => [s, { D: 1e-9, mu0: 0 }])), statistics: [lattice(['Fe3+', 'Fe2+'], 100)] }, Pt: metal() },
      regions: [{ material: 'Pt', length: 1e-8 }, { material: 'water', length: 2e-8, c0: { 'Fe3+': 10, 'Fe2+': 10, 'Na+': 100, 'Cl-': 150 } }],
      interfaces: [{ phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-4, alpha: 0.4 }] }],
      contacts: { left: held({ V: 0 }), right: { V: 0, terminal: 'Cl-', phi: 'bulk', species: Object.fromEntries(Object.keys(ions).map((s) => [s, { type: 'equilibrium', offset: 0 }])) } }, grid: { hmin: 2e-9, hmax: 4e-9, ratio: 1.1 } };
    n += check('resolved face', def, {
      zeta: (s, r) => (s.startsWith('Fe') ? 12 * r() - 6 : Math.log(0.02 + 0.5 * r())), exempt: [/^sg@/, /^ohm@/],
      judges: [[/^bv0@0$/, (c, A, x) => { const E = x.m.spec.grid.regionStart[1]; return bv(1e-4, 0.4, A, [[x.c(E, 'Fe3+') / 1000, -1], [x.c(E, 'Fe2+') / 1000, 1]]); }]],
    });
    for (const stat of [lattice(['O'], 1000), { type: 'redlich-kister', species: ['O'], cMax: 1000, A: [1.5 * RT] }]) {
      const drawn = { T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'O', z: 0, cRef: 1000 }, { name: 'R-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
        materials: { water: { epsr: 0, species: { 'Na+': { D: 2e-9, mu0: 0 }, 'Cl-': { D: 2e-9, mu0: 0 }, O: { D: 1e-9, mu0: 0 }, 'R-': { D: 1e-9, mu0: 0 } }, statistics: [stat] }, Pt: metal() },
        regions: [{ material: 'Pt', length: 1e-7 }, { material: 'water', length: 1e-6, c0: { 'Na+': 110, 'Cl-': 100, O: 500, 'R-': 10 } }],
        interfaces: [{ phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'O + e- = R-', k0: 1e-9, alpha: 0.5 }] }],
        contacts: { left: held({ V: 0 }), right: { V: 0, terminal: 'Cl-', phi: 'bulk', species: { 'Na+': { type: 'equilibrium', offset: 0 }, 'Cl-': { type: 'equilibrium', offset: 0 }, O: { type: 'equilibrium', mu: 0 }, 'R-': { type: 'equilibrium', offset: 0.1 } } } },
        grid: { hmin: 2e-7, hmax: 2e-7 } };
      n += check(`drawn, ${stat.type}`, drawn, {
        zeta: (s, r) => (s === 'O' ? 8 * r() - 4 : Math.log(0.02 + 0.3 * r())), exempt: [/^sg@/, /^ohm@/],
        judges: [[/^bv0@0$/, (c, A, x) => { const E = x.m.spec.grid.regionStart[1]; return bv(1e-9, 0.5, A, [[x.c(E, 'O') / 1000, -1], [x.c(E, 'R-') / 1000, 1]]); }]],
      });
    }
  }
  // an adsorbate's exchange at an inner plane (a resolved face): k·(c/c_ref)·(1 − θ)·(1 − e^{−A})
  for (const stat of [lattice(['Na+', 'Cl-'], 3000), dh(['Na+', 'Cl-'])]) {
    const def = bathCell(0.1, { ads: { species: 'Cl-', mu0: -5000, sites: 1e-5, g: 0, k: 1e-3 }, analytic: false, L: 2e-8, grid: { hmin: 2e-9, hmax: 4e-9, ratio: 1.1 } });
    def.regions[0].length = 1e-8;
    def.materials.water.statistics = [stat];
    n += check(`adsorbate, ${stat.type}`, def, {
      zeta: (s, r) => (stat.type === 'lattice' ? 10 * r() - 5 : Math.log(0.02 + 0.5 * r())), exempt: [/^sg@/, /^ohm@/],
      judges: [[/^adsorb@0:right$/, (c, A, x) => {
        const E = x.m.spec.grid.regionStart[1], e = Math.exp(x.level('ads@0:right') + x.level('inner@0:right') + 5000 / RT), theta = e / (1 + e);
        return 1e-3 * (x.c(E, 'Cl-') / 1000) * (1 - theta) * -Math.expm1(-A);
      }]],
    });
  }
  // through a port's window: Fe³⁺/Fe²⁺ on a lattice; HER through H_ads with H⁺ under Debye–Hückel
  // (Volmer fills a site, m = 1; Heyrovsky frees one, m = 0: θ₀^(m − αΔ), the surface at its coverage)
  {
    const def = pore({ L: 2e-6, from: 3e-7, to: 1.7e-6, grid: { hmin: 2e-7, hmax: 2e-7 }, extra: [['Fe3+', 3, 10], ['Fe2+', 2, 4]], terminal: 'e-', reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-6, alpha: 0.4 }] });
    def.materials.water.statistics = [lattice(['Fe3+', 'Fe2+'], 100)];
    const share = (m, g) => m.spec.ports[0].area * m.spec.ports[0].nodes.find((q) => q.g === g).w;
    n += check('port, lattice', def, {
      zeta: (s, r) => (s.startsWith('Fe') ? 12 * r() - 6 : Math.log(0.02 + 0.5 * r())), exempt: [/^sg@/],
      judges: [[/^pbv0@electrode:\d+$/, (c, A, x) => { const g = +/:(\d+)$/.exec(c.id)[1]; return share(x.m, g) * bv(1e-6, 0.4, A, [[x.c(g, 'Fe3+') / 1000, -1], [x.c(g, 'Fe2+') / 1000, 1]]); }]],
    });
    const h = her({ V: 0, mu0: -3e4 });
    h.materials.water.statistics = [dh(['H+', 'Cl-'])];
    const theta = (x, g) => { const e = Math.exp(x.level(`psurf@electrode:0:${g}`) + 3e4 / RT); return [e / (1 + e), 1 / (1 + e)]; };
    n += check('port surface, Debye–Hückel', h, {
      zeta: (s, r) => (s === 'H2' ? 8 * r() - 7 : Math.log(0.02 + 0.5 * r())), exempt: [/^sg@/],
      extra: (k, r) => (/^psurf@/.test(k) ? -3e4 / RT + 16 * r() - 8 : undefined),
      judges: [
        [/^pbv0@electrode:\d+$/, (c, A, x) => { const g = +/:(\d+)$/.exec(c.id)[1], [th, th0] = theta(x, g); return share(x.m, g) * bv(1e-6, 0.5, A, [[x.c(g, 'H+') / 1000, -1], [th, 1]]) * th0 ** (1 - 0.5); }],
        [/^pbv1@electrode:\d+$/, (c, A, x) => { const g = +/:(\d+)$/.exec(c.id)[1], [th, th0] = theta(x, g); return share(x.m, g) * bv(1e-7, 0.5, A, [[th, -1], [x.c(g, 'H+') / 1000, -1], [x.c(g, 'H2') / 1000, 1]]) * th0 ** (0 + 0.5); }],
      ],
    });
  }
  // a membrane between two resolved sides: K⁺ by permeability under a lattice on one side and
  // Debye–Hückel on the other, GHK at the planes' concentrations, P·(c_L·B(d) − c_R·B(−d)) with
  // d = e − ln(c_R/c_L), e = η_R − η_L; Cl⁻ by a conductance (linear in its levels: exempt)
  for (const [sL, sR] of [[lattice(['K+', 'Cl-'], 300), dh(['K+', 'Cl-'])], [null, lattice(['K+', 'Cl-'], 300)], [null, null]]) {
    const mat = (st, mu) => ({ epsr: 78.3, species: { 'K+': { D: 2e-9, mu0: mu }, 'Cl-': { D: 2e-9, mu0: 0 } }, ...(st && { statistics: [st] }) });
    const hold = { V: 0, terminal: 'Cl-', phi: 'bulk', species: { 'K+': { type: 'equilibrium', offset: 0 }, 'Cl-': { type: 'equilibrium', offset: 0 } } };
    const def = { T, species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }], materials: { a: mat(sL, 0), b: mat(sR, 0.4 * RT) },
      regions: [{ material: 'a', length: 2e-8, c0: { 'K+': 100, 'Cl-': 100 } }, { material: 'b', length: 2e-8, c0: { 'K+': 10, 'Cl-': 10 } }],
      interfaces: [{ phi: { type: 'capacitive', C: 0.01 }, dipole: 0, species: { 'K+': { type: 'permeability', P: 1e-8 }, 'Cl-': { type: 'conductance', G: 3 } } }],
      contacts: { left: hold, right: hold }, grid: { hmin: 2e-9, hmax: 4e-9, ratio: 1.1 } };
    n += check(`membrane, ${sL?.type ?? 'ideal'} | ${sR?.type ?? 'ideal'}`, def, {
      zeta: (s, r) => (sL?.type === 'lattice' || sR?.type === 'lattice' ? 6 * r() - 4 : Math.log(0.02 + 0.5 * r())), exempt: [/^sg@/, /^link@0:1$/],
      judges: [[/^link@0:0$/, (c, A, x) => {
        const g = x.m.spec.grid, cL = x.c(g.regionEnd[0], 'K+'), cR = x.c(g.regionStart[1], 'K+'), d = -A - Math.log(cR / cL);
        return 1e-8 * (cL * B(d) - cR * B(-d));
      }]],
    });
  }
  assert.ok(n > 300, `${n} rates judged`);
});
