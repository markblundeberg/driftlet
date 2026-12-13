// carry: random small teaching devices, random edits, and what dev.carry makes of them, judged with no reference
// answer: the same thing said another way has to give the same answer. Every case comes from its family and index alone.
//
//   lists     species, reactions and materials listed in reverse
//   spelling  a bath by its composition, or the same links written out; a fixed charge, or an ion with D = 0; an ion of D 1e-40 for one of D 0;
//             an equilibrium constant moved by a species' μ° or by a participant the reaction holds; an open bath edited,
//             or edited at the voltage it had and then opened
//   halves    an edit, or two halves of it
//   back      there and back, at rest and, in a closed cell, with a bias between
//   still     a uniform film at rest, edited so that nothing in it need move: it doesn't, nor does an advance after it
//   mirrored  the device turned round
//   cold      each total nothing changes, where it was what c0 makes it: what c0 makes of the new device, summed here from the
//             definition over the new device's own cells
//   ppm       an edit a millionth as large moves nothing to speak of
//   commute   two edits, one and then the other, the other and then the one, or both at once
//   quench    an edit that is no more or less material takes no time: what each box stores is what it stored, read box by box from the
//             results (the truth of one backward-Euler step as it shrinks to nothing), and the frame after it, a picosecond on, reads the same
//   limits    with a nanokelvin more; a leak of nothing and a wall; a reaction of no rate and none
//
// A relation fails by its gap: the largest difference of a voltage (or φ) in 25 mV and of a species' concentration in its own
// largest. A carry that refuses, or says by carry.amount that it missed a total, is counted as that, and fails only where the other
// way of saying it did neither; the step after it fails if it refuses at all.
//
//   npm run carry                        every family, 40 cases each
//   npm run carry -- --n 200 --jobs 4    more cases, four at a time
//   npm run carry -- --n 100 --from 1000  cases 1000 to 1099 of each: fresh draws
//   npm run carry -- pool 17             one case: its device, its edit and each relation's gap
//   npm run carry -- --save              write the summary as bench/carry.json
//   npm run carry -- --check             every family at the summary's n; fails (exit 1) on a failure the summary doesn't list or one three times as large,
//                                        and on a comparison the summary has and this run didn't make
//   npm run carry -- --tree path         the src of another tree
import { readFileSync, writeFileSync } from 'node:fs';
import { spawn } from 'node:child_process';
import { pathToFileURL, fileURLToPath } from 'node:url';
import { resolve } from 'node:path';

const T = 298.15, F = 96485.33212331001, R = 8.31446261815324, RT = R * T, VT = RT / F;
export const hash = (s) => [...s].reduce((h, c) => Math.imul(h ^ c.charCodeAt(0), 16777619) >>> 0, 2166136261);
export function rng(seed) {
  let a = seed >>> 0;
  return () => { a = (a + 0x6d2b79f5) >>> 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
}

// --- a device as this file writes it: regions { name, mat, L, fixed (mol/m³ of charge), c0 { species: mol/m³ } }, mats { eps, sp { D, mu0, cRef } },
// reactions { left, right, kf, shift }, ends { plate | bath | ohmic }, grade (a factor along the device on every c0 and fixed charge)
const pick = (r, xs) => xs[Math.floor(r() * xs.length)], between = (r, a, b) => a + (b - a) * r(), log = (r, a, b) => a * Math.exp(Math.log(b / a) * r());
const round = (v) => Number(v.toPrecision(4));
const REGION = ['one', 'two', 'three'];
function base(r, { species, regions = 1, eps, L = [5e-8, 2e-6] }) {
  const D = log(r, 1e-11, 2e-9), same = r() < 0.5, alike = r() < 0.4, mats = {};
  const sp = () => Object.fromEntries(species.map((s) => [s.name, { D: s.still ? 0 : s.slow ? 1e-40 : round(D * (r() < 0.5 ? 1 : log(r, 0.3, 3))), mu0: s.mu0 ?? 0, cRef: s.cRef ?? 1000 }]));
  const first = sp(), out = [];
  for (let k = 0; k < regions; k++) {
    const mat = same || alike ? 'm0' : `m${k}`;
    mats[mat] ??= { eps, sp: Object.fromEntries(Object.entries(first).map(([n, v]) => [n, { ...v, ...(k && v.D > 1e-30 && r() < 0.5 && { mu0: round(v.mu0 + between(r, -3000, 3000)) }) }])) };
    out.push({ name: REGION[k], mat, L: round(log(r, ...L)), fixed: 0, c0: {} });
  }
  return { species: species.map(({ name, z }) => ({ name, z })), mats, regions: out, reactions: [], ends: { left: { plate: 0.1 }, right: { plate: round(log(r, 0.02, 0.5)) } }, grade: r() < 0.3 ? round(between(r, 0.1, 0.6)) : 0, fine: r() < 0.5, blocked: [], alike };
}
// (one composition throughout)
const level = (s) => { if (s.alike) for (const q of s.regions) { q.c0 = { ...s.regions[0].c0 }; q.fixed = s.regions[0].fixed; } return s; };
const length = (s) => s.regions.reduce((v, q) => v + q.L, 0);

export const families = {
  // salts between plates: a third ion, a background that can't move, ions the faces block or pass
  salt(r) {
    const third = r() < 0.4, fixed = r() < 0.5, one = fixed && r() < 0.5, n = pick(r, [1, 1, 2, 3]);
    const species = [{ name: 'M+', z: 1 }, ...(one ? [] : [{ name: 'X-', z: -1 }]), ...(third ? [{ name: 'K+', z: pick(r, [1, 2]) }] : [])], s = base(r, { species, regions: n, eps: pick(r, [20, 78]) });
    for (const q of s.regions) {
      const f = fixed ? -round(log(r, 1, 100)) : 0, x = one ? 0 : round(log(r, 1, 100)), need = x - f, k = third ? round(between(r, 0.1, 0.9) * need) : 0, zk = s.species.at(-1).z;
      q.fixed = f; if (!one) q.c0['X-'] = x;
      if (third) q.c0['K+'] = k / zk;
      q.c0['M+'] = need - k;
    }
    if (n > 1 && r() < 0.3) s.blocked = [pick(r, s.species).name];
    return level(s);
  },
  // a salt or a neutral species dropped in as a narrow pulse, on few cells, which see more or less of it than there is
  pulse(r) {
    const z = pick(r, [0, 1, 1, 2]), s = base(r, { species: z ? [{ name: 'M+', z }, { name: 'X-', z: -z }] : [{ name: 'A', z: 0 }], regions: pick(r, [1, 1, 2]), eps: 78, L: [2e-7, 2e-6] }), c = round(log(r, 0.5, 20));
    for (const q of s.regions) for (const { name } of s.species) q.c0[name] = c;
    s.grade = 0; s.pulse = { at: between(r, 0.1, 0.9), wide: between(r, 0.02, 0.2), high: log(r, 2, 100) }; s.cells = Math.round(log(r, 8, 80));
    return s;
  },
  // neutral or charged pairs in equilibrium, and association, between walls; a site that can't move
  pool(r) {
    const kind = pick(r, ['isomers', 'isomers', 'sites', 'sites', 'pair', 'alone']), n = pick(r, [1, 1, 2, 2, 3]), still = kind === 'sites';
    const species = { isomers: [{ name: 'A', z: 0 }, { name: 'B', z: 0, still: r() < 0.3 }], sites: [{ name: 'A', z: 0 }, { name: 'S', z: 0, still }, { name: 'AS', z: 0, still }], pair: [{ name: 'M+', z: 1 }, { name: 'X-', z: -1 }, { name: 'MX', z: 0 }], alone: [{ name: 'A', z: 0 }] }[kind];
    const s = base(r, { species, regions: n, eps: 78 }), shift = round(between(r, -6000, 6000));
    for (const m of Object.values(s.mats)) for (const v of Object.values(m.sp)) v.cRef = 10;
    if (kind !== 'alone') s.reactions = [{ left: kind === 'isomers' ? ['A'] : kind === 'sites' ? ['A', 'S'] : ['M+', 'X-'], right: [species.at(-1).name], kf: kind === 'isomers' ? 1 : 0.1, shift }];
    for (const q of s.regions) { for (const { name } of species) q.c0[name] = round(log(r, 1, 50)); if (kind === 'pair') q.c0['X-'] = q.c0['M+']; if (still) { q.c0.S = species.length * 5; } }
    s.still = kind;
    return level(s);
  },
  // a film between two baths, or a bath and a plate; its own fixed charge
  bath(r) {
    const third = r() < 0.4, n = pick(r, [1, 1, 2]), fixed = r() < 0.3, species = [{ name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }, ...(third ? [{ name: pick(r, ['Na+', 'Ca2+']), z: 1 }] : [])];
    if (third && species[2].name === 'Ca2+') species[2].z = 2;
    if (r() < 0.2) species.push({ name: 'G', z: 0 });
    const s = base(r, { species, regions: n, eps: pick(r, [0, 0, 78]), L: [5e-8, 5e-6] }), mix = () => { const x = Math.ceil(log(r, 2, 200)), k = third ? Math.round(x * between(r, 0.1, 0.9)) : 0; return { 'K+': x - k, 'Cl-': x - k + k * (species[2]?.z ?? 0), ...(third && { [species[2].name]: Math.max(k, 1e-6) }), ...(species.at(-1).z === 0 && { G: round(log(r, 0.1, 10)) }) }; };
    const bath = () => ({ bath: mix(), reference: pick(r, ['phi', 'Cl-', 'K+']), offset: 0 });
    s.ends = { left: bath(), right: s.mats.m0.eps > 0 && r() < 0.3 ? { plate: 0.1 } : bath() };
    if (s.ends.right.bath) { const ph = [s.ends.left, s.ends.right].some((e) => e.reference === 'phi'); if (ph) for (const e of Object.values(s.ends)) e.reference = 'phi'; if (s.regions.at(-1).mat !== 'm0' && ph) for (const e of Object.values(s.ends)) e.reference = 'Cl-'; }
    s.grade = 0;
    for (const q of s.regions) q.c0 = { ...s.ends.left.bath };
    if (fixed && n === 3) s.regions[1].fixed = -10;
    return s;
  },
  // a membrane between two baths: a capacitance, and a conductance for each ion it passes
  membrane(r) {
    const species = [{ name: 'Na+', z: 1 }, { name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }], s = base(r, { species, regions: 2, eps: 0, L: [2e-7, 5e-6] }), mix = () => { const x = Math.ceil(log(r, 20, 400)), k = Math.ceil(x * between(r, 0.05, 0.9)); return { 'Na+': x, 'K+': k, 'Cl-': x + k }; };
    const [a, b] = [mix(), mix()]; s.regions[0].c0 = a; s.regions[1].c0 = b; s.grade = 0; s.regions.forEach((q) => { q.mat = 'm0'; });
    s.face = { C: round(log(r, 5e-3, 5e-2)), G: { 'Na+': round(log(r, 0.1, 100)), 'K+': round(log(r, 0.1, 100)), 'Cl-': round(log(r, 0.1, 100)) } };
    s.ends = { left: { bath: { ...a }, reference: 'phi', offset: 0 }, right: r() < 0.5 ? { bath: { ...b }, reference: 'phi', offset: 0 } : { seal: true } };
    return s;
  },
  // a cell's membrane: the same, with an anion it blocks on both sides
  axon(r) {
    const s = families.membrane(r), [a, b] = s.regions.map((q) => q.c0), held = [between(r, 0.02, 0.3), between(r, 0.5, 0.95)];
    if (r() < 0.5) held.reverse();
    [a, b].forEach((c, k) => { c['A-'] = round(held[k] * c['Cl-']); c['Cl-'] = c['Na+'] + c['K+'] - c['A-']; });
    s.species.push({ name: 'A-', z: -1 }); for (const m of Object.values(s.mats)) m.sp['A-'] = { ...m.sp['Cl-'] };
    s.ends.left.bath = { ...a }; if (s.ends.right.bath) s.ends.right.bath = { ...b };
    return s;
  },
  // a salt between two baths, strictly neutral, and a pair of isomers the baths hold back, fast or slow, nothing to do with it
  beside(r) {
    const s = base(r, { species: [{ name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }, { name: 'A', z: 0 }, { name: 'B', z: 0 }], regions: 1, eps: 0, L: [1e-6, 1e-3] }), mix = () => { const x = Math.ceil(log(r, 2, 200)); return { 'K+': x, 'Cl-': x }; };
    s.ends = { left: { bath: mix(), reference: 'phi', offset: 0 }, right: { bath: mix(), reference: 'phi', offset: 0 } };
    for (const n of ['A', 'B']) for (const m of Object.values(s.mats)) m.sp[n].cRef = 10;
    s.grade = 0; s.regions[0].c0 = { ...s.ends.left.bath, A: round(log(r, 1, 50)), B: round(log(r, 1, 50)) };
    s.reactions = [{ left: ['A'], right: ['B'], kf: round(log(r, 1, 1e7)), shift: round(between(r, -6000, 6000)) }]; s.still = 'isomers';
    return s;
  },
  // a couple and its salt between two electrodes, strictly neutral
  cell(r) {
    const species = [{ name: 'Ox', z: 1 }, { name: 'Red', z: 0 }, { name: 'K+', z: 1 }, { name: 'X-', z: -1 }], s = base(r, { species, regions: 1, eps: 0, L: [2e-6, 5e-5] });
    const [q] = s.regions; q.c0 = { Ox: round(log(r, 0.5, 20)), Red: round(log(r, 0.5, 20)), 'K+': round(log(r, 10, 500)) }; q.c0['X-'] = q.c0.Ox + q.c0['K+'];
    s.ends = { left: { metal: round(log(r, 1e-6, 1e-3)) }, right: { metal: round(log(r, 1e-6, 1e-3)) } };
    if (r() < 0.6) for (const e of Object.values(s.ends)) Object.assign(e, { C: round(log(r, 0.05, 0.5)), zero: round(between(r, -0.2, 0.2)) }); // (a double layer at each metal)
    s.pools = [['Ox', 'Red'], ['K+'], ['X-']];
    return s;
  },
  // electrons and holes between ohmic contacts, a dopant that may be an ion, vacancies in a background, a trap
  semi(r) {
    const kind = pick(r, ['ion dopant', 'vacancies', 'plain', 'trap']), n = kind === 'vacancies' ? 1 : 2, species = [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }, ...(kind === 'plain' ? [] : kind === 'trap' ? [{ name: 'T0', z: 0, still: true, cRef: 1 }, { name: 'T-', z: -1, still: true, cRef: 1 }] : [{ name: 'V+', z: 1, slow: kind === 'ion dopant', cRef: 1 }])];
    const s = base(r, { species, regions: n, eps: 12, L: [2e-7, 1e-6] }), Nc = 40, gap = round(between(r, 0.9, 1.4));
    for (const m of Object.values(s.mats)) { Object.assign(m.sp['e-'], { D: 2e-3, cRef: Nc, mu0: 0 }); Object.assign(m.sp['h+'], { D: 1e-3, cRef: Nc, mu0: round(gap * F) }); if (m.sp['V+']) m.sp['V+'].D = kind === 'vacancies' ? 1e-15 : 1e-40; if (m.sp['V+']) m.sp['V+'].mu0 = 0; if (m.sp['T-']) { m.sp.T0.mu0 = 0; m.sp['T-'].mu0 = -round(0.4 * F); } }
    const N = round(log(r, 1e-3, 5e-2));
    s.regions.forEach((q, k) => { q.fixed = kind === 'vacancies' ? -N : k ? -N : kind === 'plain' || kind === 'trap' ? N : 0; if (kind === 'trap') { q.c0.T0 = N / 20; q.c0['T-'] = N / 20; } if (kind === 'vacancies') q.c0['V+'] = N; if (kind === 'ion dopant') q.c0['V+'] = k ? 1e-6 * N : N; });
    s.ends = { left: { ohmic: true }, right: { ohmic: true } };
    if (kind === 'ion dopant') s.grade = 0;
    s.still = kind;
    s.reactions = [{ left: ['e-', 'h+'], right: [], kf: 1e7, shift: 0 }, ...(kind === 'trap' ? [{ left: ['e-', 'T0'], right: ['T-'], kf: 1e6, shift: 0 }] : [])];
    s.pools = kind === 'plain' ? [] : kind === 'trap' ? [['T0', 'T-']] : [['V+']];
    return s;
  },
};

// the definition, as o says it: reversed lists, links for a bath, the fixed charge an ion, the still ions slow, the reaction's shift held
export function define(s, o = {}) {
  const turn = (xs) => (o.lists ? [...xs].reverse() : xs), total = length(s), names = s.species.map((q) => q.name);
  const p = s.pulse, graded = (v, sign = 1) => (p ? { x: [0, (p.at - p.wide / 2) * s.x0, p.at * s.x0, (p.at + p.wide / 2) * s.x0, 10 * s.x0].map((x) => Math.max(x, 0)), values: [1, 1, p.high, 1, 1].map((g) => sign * g * v) } : s.grade ? { x: [0, 0.35 * s.x0, 0.55 * s.x0, 10 * s.x0], values: [1 - s.grade, 1 - s.grade, 1 + s.grade, 1 + s.grade].map((g) => sign * g * v) } : sign * v);
  const signs = [...new Set(s.regions.map((q) => Math.sign(q.fixed)).filter(Boolean))], ions = o.fixed ? signs.map((z) => ({ name: z > 0 ? 'P~' : 'N~', z })) : [];
  const species = turn([...s.species, ...ions, ...(s.ends.left.metal ? [{ name: 'e-', z: -1 }] : [])]);
  const materials = Object.fromEntries(turn(Object.entries(s.mats)).map(([m, { eps, sp }]) => [m, { epsr: eps, species: Object.fromEntries(turn([...Object.entries(sp).map(([n, v]) => [n, { ...v, D: v.D === 0 && o.slow ? 1e-40 : v.D, mu0: v.mu0 + (o.held ? 0 : shiftOf(s, n)) + (o.gauge ? R * (s.T ?? T) * Math.log(3) : 0), cRef: v.cRef * (o.gauge ? 3 : 1) }]), ...ions.map(({ name }) => [name, { D: 0, mu0: 0, cRef: 1000 }])])) }]));
  if (s.ends.left.metal) materials.Pt = { conductor: { species: 'e-', conductivity: 9e6 } };
  const regions = s.regions.map((q) => ({ name: q.name, material: q.mat, length: q.L, ...(q.fixed && !o.fixed && { fixedCharge: graded(Math.abs(q.fixed) * F, Math.sign(q.fixed)) }),
    c0: Object.fromEntries(turn([...Object.entries(q.c0).map(([n, v]) => [n, graded(v)]), ...ions.filter(({ z }) => z * q.fixed > 0).map(({ name }) => [name, graded(Math.abs(q.fixed))]), ...ions.filter(({ z }) => !(z * q.fixed > 0)).map(({ name }) => [name, 1e-12])])) }));
  if (s.ends.left.ohmic) for (const q of regions) { if (s.species.length === 2) delete q.c0; }
  const wet = regions.map((q) => q.name), interfaces = {};
  for (let k = 1; k < wet.length; k++) interfaces[`${wet[k - 1]}|${wet[k]}`] = { ...(s.mats.m0.eps === 0 ? { phi: 'uncharged' } : s.regions[k - 1].mat !== s.regions[k].mat && { dipole: 0 }), species: Object.fromEntries([...names, ...ions.map((q) => q.name)].map((n) => [n, s.blocked.includes(n) || ions.some((q) => q.name === n) ? 'blocked' : 'equilibrium'])) };
  if (s.face) interfaces['one|two'] = { capacitance: { C: s.face.C }, diffuse: { epsr: 78 }, species: Object.fromEntries(names.map((n) => [n, o.sealed || !s.face.G[n] ? 'blocked' : { type: 'conductance', G: s.face.G[n] * (o.leak ? 1e-30 : 1) }])) };
  const end = (side) => {
    const e = s.ends[side];
    if (e.seal) return { species: Object.fromEntries(names.map((n) => [n, 'blocked'])), phi: 'uncharged', V: 0 };
    if (e.plate) return { capacitance: { C: e.plate, zeroCharge: e.zero ?? 0 }, V: 0 };
    if (e.ohmic) return { terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'uncharged', V: 0 };
    if (e.metal) return { terminal: 'e-', species: { 'e-': 'equilibrium' }, V: 0 };
    const c = e.bath, ref = e.reference, kept = names.filter((n) => c[n] === undefined), back = kept.length && { sealed: kept };
    if (!o.links) return { bath: { c: Object.fromEntries(turn(Object.entries(c))), reference: ref, ...(ref !== 'phi' && e.offset && { offset: e.offset }), ...back }, phi: 'uncharged', V: 0 };
    const mat = s.mats[(side === 'left' ? s.regions[0] : s.regions.at(-1)).mat].sp, level = (n) => mat[n].mu0 + shiftOf(s, n) + R * (s.T ?? T) * Math.log(c[n] / mat[n].cRef), z = (n) => s.species.find((q) => q.name === n).z;
    const zero = ref === 'phi' ? 0 : level(ref) / (z(ref) * F) - e.offset;
    return { terminal: ref === 'phi' ? names.find((n) => z(n)) : ref, species: Object.fromEntries(turn(Object.keys(c)).map((n) => [n, z(n) ? { type: 'equilibrium', offset: level(n) / (z(n) * F) - zero } : { type: 'equilibrium', mu: level(n) }]).concat(kept.map((n) => [n, 'blocked']))), phi: 'uncharged', V: 0 };
  };
  const contacts = { left: end('left'), right: end('right') };
  if (s.ends.left.metal) {
    regions.unshift({ name: 'Pt1', material: 'Pt', length: 1e-6 }); regions.push({ name: 'Pt2', material: 'Pt', length: 1e-6 });
    const face = ({ metal: k0, C, zero }) => ({ ...(C ? { capacitance: { C, zeroCharge: zero }, diffuse: { epsr: 78 } } : { phi: 'uncharged' }), reactions: [{ equation: 'Ox + e- = Red', k0: k0 * (o.gauge ? 3 : 1), alpha: 0.5 }] }); // (its rate goes as k₀/cRef)
    interfaces['Pt1|one'] = face(s.ends.left); interfaces['one|Pt2'] = face(s.ends.right);
  }
  const def = { T: s.T ?? T, ...(s.r0 && { geometry: { type: 'cylindrical', r0: s.r0 } }), species, materials, regions, interfaces, contacts, ...(s.reactions.length && !o.none && { bulkReactions: turn(s.reactions).map((q) => ({ equation: `${[...q.left, ...(o.held ? ['W'] : [])].join(' + ')} = ${q.right.join(' + ') || '0'}`, ...(o.held && { fixed: { W: -q.shift } }), kf: Object.fromEntries(Object.keys(s.mats).map((m) => [m, q.kf * (o.still ? 1e-30 : 1)])) })) }), ...(s.cells ? { grid: { hmin: s.x0 / (s.cells - 0.5), hmax: s.x0 / (s.cells - 0.5), ratio: 1 } } : !s.fine && { grid: { hmin: Math.min(s.x0 / 400, debye(s) / 3), hmax: s.x0 / 25 } }) };
  // (a band's carrier is one by its band, whatever its name)
  if (s.ends.left.ohmic) for (const m of Object.values(materials)) { m.species['e-'].band = 'conduction'; m.species['h+'].band = 'valence'; }
  return o.names ? JSON.parse(JSON.stringify(def).replace(/"[^"]*"/g, (q) => q.replace('e-', 'electron').replace('h+', 'hole'))) : def;
}
// (a reaction's equilibrium moved by its product's μ°, or by what the reaction holds)
const shiftOf = (s, n) => s.reactions.reduce((v, q) => v + (q.right[0] === n ? q.shift : 0), 0);
// (the thinnest screening length of its ions, for a grid that shows its layers)
const debye = (s) => Math.min(...s.regions.map((q) => { const I = Object.entries(q.c0).reduce((v, [n, c]) => { const { z } = s.species.find((g) => g.name === n); return v + z * z * c * (1 + s.grade); }, Math.abs(q.fixed)); return I > 0 && s.mats[q.mat].eps > 0 ? Math.sqrt((s.mats[q.mat].eps * 8.8541878128e-12 * RT) / (F * F * I)) : Infinity; }));

// --- the edits: each a device from a device and how far to go (1 the whole of it)
const copy = (s) => structuredClone(s);
export function editOf(r, s) {
  const mobile = s.species.filter((q) => Object.values(s.mats).every((m) => m.sp[q.name].D > 1e-30)), kinds = { length: 5, D: 1, eps: 1, ...(mobile.length && { mu: 2, cRef: 1 }), ...(s.regions.length > 1 && { boundary: 3, all: 1 }) };
  if (s.ends.right.plate) Object.assign(kinds, { C: 1, zero: 1 });
  if (s.ends.left.C) Object.assign(kinds, { layer: 4 });
  if (s.ends.right.bath) Object.assign(kinds, { salt: 4, ...(s.ends.right.reference !== 'phi' && { wire: 3 }) });
  if (s.reactions.length && !s.ends.left.ohmic) Object.assign(kinds, { K: 2, kf: 1 });
  if (s.mats.m0.eps === 0) delete kinds.eps;
  if (!s.ends.left.ohmic) kinds.T = 2;
  if (s.ends.left.plate && s.ends.right.plate && !s.grade) kinds.geometry = 1;
  if (s.face) Object.assign(kinds, { membrane: 4, leak: 2, boundary: 0, all: 0 });
  if (s.ends.left.ohmic) Object.assign(kinds, { doping: 3, boundary: 0 });
  const bag = Object.entries(kinds).flatMap(([k, n]) => Array(n).fill(k)), names = r() < 0.15 ? [pick(r, bag), pick(r, bag)] : [pick(r, bag)], other = pick(r, bag.filter((n) => !names.includes(n)));
  const one = (kind) => {
    const k = Math.floor(r() * s.regions.length), f = round(pick(r, [between(r, 0.5, 0.95), between(r, 1.05, 2)])), sp = (mobile.length ? pick(r, mobile) : s.species[0]).name, m = pick(r, Object.keys(s.mats)), d = round(between(r, -4000, 4000)), everywhere = r() < 0.5, u = r();
    return ({
      length: (q, t) => { q.regions[k].L *= f ** t; }, all: (q, t) => { for (const g of q.regions) g.L *= f ** t; },
      boundary: (q, t) => { const [a, b] = [q.regions[Math.min(k, q.regions.length - 2)], q.regions[Math.min(k, q.regions.length - 2) + 1]], move = t * (u * 1.6 - 0.8) * (u < 0.5 ? a.L : b.L); a.L += move; b.L -= move; },
      D: (q, t) => { q.mats[m].sp[sp].D *= f ** t; }, eps: (q, t) => { q.mats[m].eps *= f ** t; },
      mu: (q, t) => { for (const g of everywhere ? Object.keys(q.mats) : [m]) q.mats[g].sp[sp].mu0 += t * d; }, cRef: (q, t) => { for (const g of everywhere ? Object.keys(q.mats) : [m]) q.mats[g].sp[sp].cRef *= f ** t; },
      C: (q, t) => { q.ends.right.plate *= f ** t; }, layer: (q, t) => { q.ends[u < 0.5 ? 'left' : 'right'].C *= f ** t; }, zero: (q, t) => { q.ends.right.zero = (q.ends.right.zero ?? 0) + (t * d) / 40000; },
      salt: (q, t) => { for (const n of Object.keys(q.ends.right.bath)) q.ends.right.bath[n] *= f ** t; }, wire: (q, t) => { q.ends.right.offset += (t * d) / 40000; },
      K: (q, t) => { q.reactions[0].shift += t * d; }, kf: (q, t) => { q.reactions[0].kf *= f ** t; }, doping: (q, t) => { const g = q.regions[k]; g.fixed *= f ** t; }, T: (q, t) => { q.T = T + t * (u * 60 - 20); }, geometry: (q, t) => { if (t) q.r0 = s.x0 * (0.3 + 3 * u); }, membrane: (q, t) => { q.face.C *= f ** t; }, leak: (q, t) => { q.face.G[sp] *= f ** (3 * t); },
    })[kind];
  }, parts = names.map(one), too = other && one(other);
  return { names, other, to: (q, t) => { const out = copy(q); for (const p of parts) p(out, t); return out; }, and: (q) => { const out = copy(q); too(out, 1); return out; } };
}

// the patch between two definitions: the paths whose values differ
export function patchOf(a, b, path = '', out = {}) {
  const named = (v) => Array.isArray(v) && v.every((q) => q && typeof q === 'object' && q.name !== undefined);
  if (JSON.stringify(a) === JSON.stringify(b)) return out;
  if (path === 'bulkReactions' || /\/c0$|\/fixedCharge$|\/species\/[^/]+$/.test(path) && !/^materials/.test(path) || a === null || b === null || typeof a !== 'object' || typeof b !== 'object' || (Array.isArray(a) && !named(a))) { out[path] = b; return out; }
  const at = (v) => (named(v) ? Object.fromEntries(v.map((q) => [q.name, q])) : v), A = at(a), B = at(b);
  for (const k of Object.keys(B)) patchOf(A[k], B[k], path ? `${path}/${k}` : k, out);
  for (const k of Object.keys(A)) if (!(k in B)) out[path ? `${path}/${k}` : k] = undefined;
  return out;
}

// --- a state, each a device is put in the same way however it is spelled
function stateOf(dev, plan) {
  const { how, V, by, right } = plan, ok = (r) => { if (!r.ok) throw new Skip(`state: ${String(r.reason).slice(0, 120)}`); return r; }, go = { promise: false, numerics: { maxAttempts: 3000 } };
  if (how === 'mid') return ok(dev.advance({ by, ...go }));
  const rest = ok(dev.solve());
  if (how === 'rest' || !right) return rest;
  const on = ok(dev.solve({ from: rest, V: { right: V } }));
  if (how === 'biased') return on;
  if (how === 'open') return ok(dev.solve({ from: on, I: { right: 0 } }));
  return ok(dev.advance({ from: how === 'opening' ? on : rest, by, ...(how === 'opening' ? { I: { right: 0 } } : { V: { right: V } }), ...go }));
}
class Skip extends Error {}

// the largest difference between two results at one set of nodes (b turned round: mirrored)
export function gap(a, b, { mirror = false, skip = [], volts = true, as = null } = {}) {
  if (as && Object.values(as).some((n) => b.c[n])) b = { ...b, c: Object.fromEntries(Object.keys(a.c).map((n) => [n, b.c[as[n] ?? n]])) };
  if (a.x.length !== b.x.length) return { gap: NaN, what: `${a.x.length} and ${b.x.length} nodes` };
  const n = a.x.length, out = { gap: 0, what: 'nothing' }, see = (g, what) => { if (g > out.gap || Number.isNaN(g)) { out.gap = g; out.what = what; } };
  const at = (k) => (mirror ? n - 1 - k : k), show = (v) => Number(v.toPrecision(6));
  const all = Math.max(...Object.keys(a.c).flatMap((s) => (b.c[s] ? a.c[s].filter(Number.isFinite) : [])));
  for (const s of Object.keys(a.c)) {
    if (skip.includes(s) || !b.c[s]) continue;
    // (a species a hundred-thousandth of the rest weighs as that much)
    const most = Math.max(1e-5 * all, ...a.c[s].filter(Number.isFinite), ...b.c[s].filter(Number.isFinite));
    a.c[s].forEach((v, k) => { const w = b.c[s][at(k)]; if (Number.isFinite(v) !== Number.isFinite(w)) see(Infinity, `${s} ${v} for ${w} at node ${k}`); else if (Number.isFinite(v)) see(Math.abs(v - w) / most, `${s} ${show(v)} for ${show(w)} mol/m³ at node ${k}`); });
  }
  // (φ against the first node's, which the terminals' V places)
  if (volts && a.phi && b.phi) a.phi.forEach((v, k) => { const d = v - a.phi[0] - (b.phi[at(k)] - b.phi[at(0)]); if (Number.isFinite(d)) see(Math.abs(d) / 0.025, `φ ${show(v - a.phi[0])} for ${show(b.phi[at(k)] - b.phi[at(0)])} V at node ${k}`); });
  if (volts) for (const t of Object.keys(a.terminals)) { const u = mirror ? { left: 'right', right: 'left' }[t] : t, d = a.terminals[t].V - (mirror ? b.terminals[u].V : b.terminals[t].V); see(Math.abs(d) / 0.025, `V ${t} ${show(a.terminals[t].V)} for ${show(b.terminals[u].V)} V`); }
  return out;
}

// ∫ over the device of a combination of species, from a function of (species, node, region); the definition's c0, or a result's c
function integral(x, region, value, r0) {
  let sum = 0;
  for (let k = 0; k < x.length; k++) {
    const before = k > 0 && region[k - 1] === region[k] ? (x[k] - x[k - 1]) / 2 : 0, after = k < x.length - 1 && region[k + 1] === region[k] ? (x[k + 1] - x[k]) / 2 : 0;
    const v = value(k); if (Number.isFinite(v)) sum += v * (before + after) * (r0 ? r0 + x[k] + (after - before) / 2 : 1);
  }
  return sum;
}
const tableAt = (v, x) => { if (typeof v === 'number') return v; let k = 0; while (k < v.x.length - 2 && v.x[k + 1] <= x) k++; const f = Math.min(Math.max((x - v.x[k]) / (v.x[k + 1] - v.x[k]), 0), 1); return v.values[k] + f * (v.values[k + 1] - v.values[k]); };
const coldTotal = (def, r, names) => integral(r.x, r.region, (k) => names.reduce((v, n) => { const c = def.regions[r.region[k]].c0?.[n]; return c === undefined ? v : v + tableAt(c, r.x[k]); }, 0), def.geometry?.r0);
// (the same without a grid: ∫ c0 itself, exact for tables)
function wholeTotal(def, names) {
  let sum = 0, x0 = 0; const r0 = def.geometry?.r0, regions = def.regions;
  for (const { length: L, c0 = {} } of regions) {
    for (const n of names) if (c0[n] !== undefined) {
      const cuts = [x0, ...(c0[n].x ?? []).filter((x) => x > x0 && x < x0 + L), x0 + L], at = (x) => tableAt(c0[n], x) * (r0 ? r0 + x : 1);
      for (let k = 1; k < cuts.length; k++) { const [a, b] = [cuts[k - 1], cuts[k]]; sum += ((b - a) / 6) * (at(a) + 4 * at((a + b) / 2) + at(b)); }
    }
    x0 += L;
  }
  return sum;
}
const total = (r, names, r0) => integral(r.x, r.region, (k) => names.reduce((v, n) => v + (r.c[n]?.[k] || 0), 0), r0);
function poolsOf(s) {
  const passes = new Set(Object.values(s.ends).flatMap((e) => Object.keys(e.bath ?? {}))), pools = s.pools ?? (!s.reactions.length ? s.species.map((q) => [q.name]) : s.still === 'isomers' ? [['A', 'B']] : s.still === 'sites' ? [['A', 'AS'], ['S', 'AS']] : [['M+', 'MX'], ['X-', 'MX']]);
  return pools.filter((p) => !p.some((n) => passes.has(n)));
}

const CLOSE = { commute: 1e-3, quench: 1e-6, limits: 1e-4, lists: 1e-5, spelling: 1e-3, halves: 1e-3, back: 1e-4, still: 1e-5, mirrored: 1e-4, cold: 1e-6, ppm: 1e-3, regrid: 1e-8 };
// one case: { family, k, edit, state, relations: { name: 'ok' | 'said' | 'refused' | { gap, what } } }
export function runCase(compile, family, k, show = false) {
  const r = rng(hash(family) + k), s = families[family](r); s.x0 = length(s);
  const edit = editOf(r, s), tau = Math.min(...s.regions.map((q) => q.L * q.L)) / Math.max(...Object.values(s.mats).flatMap((m) => Object.values(m.sp).map((v) => v.D))), plan = { how: pick(r, ['rest', 'rest', 'biased', 'open', 'open', 'mid', 'stepping', 'opening']), V: round(between(r, -0.3, 0.3)), by: round(tau * log(r, 1e-2, 1)), right: !s.ends.right.seal };
  const out = { family, k, edit: `${[s.grade && 'graded', s.still].filter(Boolean).map((w) => `${w}, `).join('')}${edit.names.join(' + ')}`, state: plan.how, relations: {} }, next = edit.to(s, 1), closed = !Object.values(s.ends).some((e) => e.bath || e.ohmic), soon = tau / 1000;
  const devs = new Map(), device = (q, o = {}) => { const id = JSON.stringify([q, o]); if (!devs.has(id)) devs.set(id, { dev: compile(define(q, o)), def: define(q, o) }); return devs.get(id); };
  // the edited device of one spelled o, its state put there
  const onto = (q, to, o = {}) => { const d = device(q, o); return d.dev.edit(patchOf(d.def, define(to, o))); }, starts = new Map(), start = (o = {}) => { const id = JSON.stringify(o); if (!starts.has(id)) starts.set(id, stateOf(device(s, o).dev, plan)); return starts.get(id); };
  const carried = (dev, from) => { const c = dev.carry(from); return { c, said: c.ok && c.warnings.some((w) => w.amounts) }; };
  let state, whole, now, on;
  try { state = start(); whole = onto(s, next); now = carried(whole, state); } catch (e) { if (show) console.log(e); return { ...out, skipped: `${e.constructor.name}: ${e.message}`.slice(0, 200) }; }
  if (show) { console.log(JSON.stringify(define(s), null, 1)); console.log(out.edit, JSON.stringify(patchOf(define(s), define(next))), JSON.stringify(plan)); console.log(now.c.ok ? now.c.warnings.map((w) => w.message) : now.c.reason); }
  // (a and b: two ways' carries, as close as their states were, or close; on cells of another count, as the grid allows)
  const judge = (name, way, opts = {}) => {
    let v;
    try {
      const { a = now, b, was = 0, close = CLOSE[name.split(':')[0]] } = way();
      if (!a.c.ok || !b.c.ok) v = a.c.ok === b.c.ok ? 'refused' : { gap: Infinity, what: `refused one way: ${(a.c.ok ? b : a).c.reason.slice(0, 160)}` };
      else {
        const g = gap(a.c, b.c, opts), far = Math.max(close, 30 * was);
        v = g.gap <= far ? 'ok' : Number.isNaN(g.gap) ? { gap: Infinity, what: g.what } : (a.said || b.said) && opts.mayMiss ? 'said' : g;
        if (v === 'ok' && opts.after) { const go = (d, c) => d.advance({ from: c, by: soon, promise: false, numerics: { maxAttempts: 2000 } }), [x, y] = [a === now ? (on ??= go(whole, now.c)) : go(opts.after[0], a.c), go(opts.after[1](), b.c)]; if (!x.ok || !y.ok) v = { gap: Infinity, what: `a step on refuses, ${x.ok ? 'said the other way' : y.ok ? 'said this way' : 'said either way'}: ${(x.ok ? y : x).reason.slice(0, 160)}` }; else { const h = gap(x, y, opts); if (!(h.gap <= Math.max(10 * close, 30 * was))) v = { gap: h.gap, what: `a step on: ${h.what}` }; } }
      }
    } catch (e) { if (e instanceof Skip) return; v = /^(DefinitionError|CompileError|CallError)$/.test(e.name) ? undefined : { gap: Infinity, what: `threw ${e.name}: ${e.message.slice(0, 160)}` }; if (show) console.log(name, e.message); if (v === undefined) return; }
    out.relations[name] = v;
  };
  // (onto cells of another count, as the grid allows: less of a front that is still steep)
  const sameCells = whole.x.length === device(s).dev.x.length, coarse = s.cells ? 0.5 : ['mid', 'stepping', 'opening'].includes(plan.how) ? 0.2 : 0.05;
  // (a layer keeps its width in a longer region, so it is put on cells that aren't quite where its own were, however many there are)
  const layered = [edit.other, ...edit.names].some((n) => ['length', 'all', 'boundary'].includes(n)) && s.species.some(({ name, z }) => { const v = z ? state.c[name] : []; const on = v?.filter(Number.isFinite) ?? []; return on.some((c) => Math.abs(c / on[0] - 1) > 1e-6); }), alike = (name) => (layered ? Math.max(CLOSE[name], 0.01) : CLOSE[name]);
  // the same device and edit, spelled o
  const spelled = (name, o, opts = {}) => { let d; judge(name, () => { const from = start(o); d = onto(s, next, o); return { b: carried(d, from), was: gap(state, from, opts).gap, ...(!sameCells && (o.slow || o.fixed) && { close: coarse }) }; }, { ...opts, after: [whole, () => d] }); };
  spelled('lists', { lists: true });
  const still = Object.values(s.mats).some((m) => Object.values(m.sp).some((v) => v.D === 0));
  if (Object.values(s.ends).some((e) => e.bath)) spelled('spelling: links', { links: true });
  if (s.regions.some((q) => q.fixed) && !s.ends.left.ohmic) spelled('spelling: fixed', { fixed: true }, { skip: ['P~', 'N~'] });
  if (still) spelled('spelling: slow', { slow: true });
  if (s.reactions.length && !s.ends.left.ohmic && s.still !== 'pair') spelled('spelling: held', { held: true });
  if (s.ends.right.bath && !s.face && ['open', 'opening'].includes(plan.how)) judge('spelling: opened after', () => {
    // (past the film's own screening time, for the two to be one state again)
    const long = Math.max(soon / 100, s.mats.m0.eps > 0 ? (100 * debye(s) * debye(s)) / Math.min(...Object.values(s.mats).flatMap((m) => Object.values(m.sp).map((v) => v.D))) : 0), go = (d, from, c) => { const a = d.advance({ from, by: long, ...c, promise: false }); if (!a.ok) throw new Skip(a.reason); return { c: a, said: false }; };
    const held = device(s).dev.advance({ from: state, by: soon / 1e4, V: { right: state.terminals.right.V }, promise: false }); if (!held.ok || !now.c.ok) throw new Skip('held');
    const c = whole.carry(held); if (!c.ok) throw new Skip('held');
    return { a: go(whole, now.c, {}), b: go(whole, c, { I: { right: 0 } }), close: 0.02 };
  });
  judge('halves', () => { const half = onto(s, edit.to(s, 0.5)), end = half.edit(patchOf(define(edit.to(s, 0.5)), define(next))), m = carried(half, state); if (!m.c.ok) throw new Skip('half refused'); const same = sameCells && half.x.length === whole.x.length, b = carried(end, m.c); return { b: { c: b.c, said: b.said || m.said }, close: same ? alike('halves') : coarse }; }, { mayMiss: true });
  if (now.c.ok) {
    const home = device(s).dev;
    judge('back', () => { const b = carried(home, now.c); return { a: { c: state, said: false }, b: { c: b.c, said: b.said || now.said }, close: sameCells ? alike('back') : coarse }; }, { mayMiss: true });
    if (closed && plan.how !== 'mid' && plan.how !== 'stepping' && plan.how !== 'opening' && !s.ends.left.metal) judge('back: biased between', () => {
      const at = plan.how === 'rest' ? 0 : plan.V, held = home.solve({ from: state, V: { right: at } }), there = whole.solve({ from: whole.carry(held), V: { right: at + 0.2 } }); if (!there.ok) throw new Skip(there.reason);
      const b = carried(home, there), z = b.c.ok ? home.solve({ from: b.c, V: { right: at } }) : b.c; if (b.c.ok && !z.ok) throw new Skip(z.reason);
      return { a: { c: held, said: false }, b: { c: z, said: b.said }, close: 1e-4 };
    }, { mayMiss: true });
    // at rest and flat, and edited so that it need not stir
    const flat = (q) => Object.values(q.c).every((v) => { const most = Math.max(...v.filter(Number.isFinite)); return v.every((w) => !Number.isFinite(w) || Math.abs(w / most - 1) < 1e-7); });
    const quiet = (!s.reactions.length || ['rest', 'open', 'biased'].includes(plan.how)) && edit.names.every((n) => ['length', 'all', 'D', 'kf', 'eps', 'boundary'].includes(n)) && flat(state) && !s.grade && !s.pulse && Object.values(state.terminals).every((t) => Math.abs(t.V) < 1e-7);
    if (quiet && poolsOf(s).every((p) => { const d = define(next), was = total(state, p) / length(s), will = coldTotal(d, now.c, p) / (length(next) * (s.ends.left.metal ? 1 : 1)); return Math.abs(was / will - 1) < 1e-6; })) {
      const level = { c: { x: now.c.x, c: Object.fromEntries(Object.entries(state.c).map(([n, v]) => { const at = v.find(Number.isFinite); return [n, now.c.c[n].map((w) => (Number.isFinite(w) ? at : NaN))]; })), terminals: state.terminals, ok: true }, said: false };
      judge('still', () => ({ b: level }));
      judge('still: a step on', () => { const a = whole.advance({ from: now.c, by: 10 * soon, promise: false }); if (!a.ok) throw new Skip(a.reason); return { a: { c: a }, b: now }; });
    }
    for (const p of poolsOf(s)) { const was = total(state, p), meant = coldTotal(define(s), state, p); if (!(Math.abs(was / meant - 1) < 1e-7)) continue; const is = total(now.c, p, next.r0), want = coldTotal(define(next), now.c, p), g = Math.abs(is / want - 1), sample = (Math.abs(want - wholeTotal(define(next), p)) + Math.abs(was - wholeTotal(define(s), p))) / want; // (as near as either grid samples it.) (onto other cells, sites that can't move are spread over them as they were)
      const spread = !sameCells && p.some((n) => Object.values(s.mats).some((m) => m.sp[n]?.D === 0)); out.relations[`cold: ${p.join(' + ')}`] = g <= (spread ? 1e-3 : CLOSE.cold) ? 'ok' : g <= 2 * sample ? 'ok' : now.said ? 'said' : { gap: g, what: `${p.join(' + ')} ${is.toPrecision(7)} for ${want.toPrecision(7)} mol/m²` }; }
  }
  // on other cells alone, far coarser or finer: every total it has, but where a graded fixed charge's own sample is another there
  if (closed && poolsOf(s).length && !(s.grade && s.regions.some((q) => q.fixed))) judge('regrid', () => {
    const L = length(s), dev = device(s).dev, worst = Math.max(...[[L / 9, L / 9], [L / 70, L / 23]].map(([hmin, hmax]) => { const c = dev.regrid({ hmin, hmax }).carry(state); if (!c.ok) throw new Skip('regrid'); return Math.max(...poolsOf(s).map((p) => Math.abs(total(c, p) / total(state, p) - 1))); }));
    const flat = (v) => ({ c: { x: [0], c: { total: [v] }, terminals: {}, ok: true } }); return { a: flat(1 + worst), b: flat(1) };
  });
  // the state put on other cells and solved there first: a grid's own sample of c0 is no history
  if (now.c.ok && closed && !s.pulse && poolsOf(s).length && plan.how === 'rest' && edit.names.some((n) => ['length', 'all', 'boundary'].includes(n))) judge('cold: after a regrid', () => {
    const L = length(s), dev = device(s).dev, other = dev.regrid({ hmin: Math.min(L / 700, debye(s) / 4), hmax: L / 33 }), there = other.carry(state); if (!there.ok) throw new Skip('regrid');
    const at = other.solve({ from: there }), d = at.ok && other.edit(patchOf(define(s), define(next))), c = at.ok && d.carry(at); if (!c?.ok) throw new Skip('regrid');
    const worst = Math.max(...poolsOf(s).map((p) => Math.abs(total(c, p, next.r0) / coldTotal(define(next), c, p) - 1)));
    const flat = (v) => ({ c: { x: [0], c: { total: [v] }, terminals: {}, ok: true } }); return { a: flat(1 + worst), b: flat(1), close: 1e-3 };
  });
  // the edit, another grid, the edit undone, and the first grid again: every total it had
  if (now.c.ok && closed && poolsOf(s).length) judge('back: over another grid', () => {
    const L = length(s), home = device(s), worst = Math.max(...[[L / 9, L / 9], [L / 400, L / 60]].map(([hmin, hmax]) => {
      let dev = whole, c = now.c;
      for (const step of [(d) => d.regrid({ hmin, hmax }), (d) => d.edit(patchOf(define(next), define(s))), () => home.dev]) { dev = step(dev); c = dev.carry(c); if (!c.ok) throw new Skip('refused between'); if (c.warnings.some((w) => w.amounts)) throw new Skip('said'); }
      return Math.max(...poolsOf(s).map((p) => Math.abs(total(c, p) / total(state, p) - 1)));
    }));
    // (sites that can't move are spread over each grid's cells as they were, half a cell off at a region's end)
    const flat = (v) => ({ c: { x: [0], c: { total: [v] }, terminals: {}, ok: true } }); return { a: flat(1 + worst), b: flat(1), close: still ? 5e-3 : 1e-6 };
  });
  // (a film its vacancies compensate exactly: a millionth more doping is many times what is left)
  if (!(s.still === 'vacancies' && edit.names.includes('doping')) && !edit.names.includes('geometry')) judge('ppm', () => { const d = onto(s, edit.to(s, 1e-6)), b = carried(d, state); return { a: { c: state, said: false }, b, close: d.x.length === state.x.length ? CLOSE.ppm : coarse }; });
  // two edits, in either order and at once (a boundary's move is of the lengths it finds, so it goes first or last)
  if (edit.other && ![...edit.names, edit.other].includes('boundary')) {
    const both = edit.and(next), first = edit.and(s), then = (a, b, d, c) => carried(d.edit(patchOf(define(a), define(b))), c);
    const chain = (mid) => { const d = onto(s, mid), m = carried(d, state); if (!m.c.ok) throw new Skip('refused between'); const e = then(mid, both, d, m.c); return { c: e.c, said: e.said || m.said }; };
    let once;
    const at = () => { const c = (once ??= carried(onto(s, both), state)); return { c, close: !c.c.ok || (c.c.x.length === state.x.length) ? alike('commute') : coarse }; };
    out.edit += ` (and ${edit.other})`;
    judge('commute: one, then the other', () => { const { c, close } = at(); return { a: chain(next), b: c, close }; }, { mayMiss: true });
    judge('commute: the other, then the one', () => { const { c, close } = at(); return { a: chain(first), b: c, close }; }, { mayMiss: true });
  }
  if (now.c.ok) {
    // (a carrier is let through: its contacts bring it within any step a page shows)
    if (sameCells && !edit.names.some((n) => ['length', 'all', 'boundary', 'geometry', 'doping'].includes(n))) judge('quench', () => {
      const pile = (r) => { const x = [], c = Object.fromEntries(Object.keys(r.c).filter((n) => n !== 'e-' && n !== 'h+').map((n) => [n, []])); r.x.forEach((v, k) => { const w = ((r.region[k - 1] === r.region[k] ? v - r.x[k - 1] : 0) + (r.region[k + 1] === r.region[k] ? r.x[k + 1] - v : 0)) / 2, join = k && r.x[k - 1] === v; if (!join) x.push(v); for (const n of Object.keys(c)) { const a = (k === 0 && s.ends.left.bath) || (k === r.x.length - 1 && s.ends.right.bath) ? NaN : r.c[n][k] * w; if (join) c[n][x.length - 1] = [c[n][x.length - 1], a].filter(Number.isFinite).reduce((p, q) => p + q, 0); else c[n].push(a); } }); return { x, c, terminals: {}, ok: true }; };
      return { a: { c: pile(now.c) }, b: { c: pile(state) } };
    }, { volts: false });
    judge('quench: the next frame', () => { const a = whole.advance({ from: now.c, by: Math.min(1e-12, soon * 1e-6), promise: false, numerics: { maxAttempts: 2000 } }); if (!a.ok) { if (device(s).dev.advance({ from: state, by: Math.min(1e-12, soon * 1e-6), promise: false, numerics: { maxAttempts: 2000 } }).ok) throw new Error(`the next frame refuses: ${a.reason}`); throw new Skip(a.reason); } return { b: { c: a }, close: 0.01 }; });
  }
  judge('limits: a nanokelvin', () => ({ b: carried(onto(s, { ...next, T: (next.T ?? T) + 1e-9 }), state) }));
  const limit = (name, a, b) => judge(name, () => ({ a: carried(onto(s, next, a), start(a)), b: carried(onto(s, next, b), start(b)), was: gap(start(a), start(b)).gap }));
  if (s.face) limit('limits: no leak', { leak: true }, { sealed: true });
  if (s.reactions.length && !s.ends.left.ohmic && !edit.names.includes('kf') && !edit.names.includes('K')) limit('limits: no reaction', { still: true }, { none: true });
  spelled('spelling: gauge', { gauge: true });
  if (s.ends.left.ohmic) spelled('spelling: names', { names: true }, { as: { 'e-': 'electron', 'h+': 'hole' } });
  if (!s.grade && !s.pulse && !next.r0) judge('mirrored', () => {
    const turn = (q) => ({ ...copy(q), regions: [...copy(q).regions].reverse(), ends: { left: copy(q).ends.right, right: copy(q).ends.left } }), d = compile(define(turn(s))), n = d.edit(patchOf(define(turn(s)), define(turn(next))));
    // (driven from the right still: at rest, or from the start, where neither end is told apart)
    if (!['rest', 'mid'].includes(plan.how)) throw new Skip('driven');
    // (a grid graded from the left isn't its own mirror image)
    const end = length(next), turned = (a, b, L) => a.x.length === b.x.length && a.x.every((x, j) => Math.abs(x - (L - b.x[a.x.length - 1 - j])) < 1e-6 * L);
    const from = stateOf(d, plan); if (!turned(whole, n, end) || !turned(device(s).dev, d, length(s))) throw new Skip('grid'); return { b: carried(n, from), was: gap(state, from, { mirror: true }).gap };
  }, { mirror: true });
  return out;
}

// What each case came to, relation by relation: { 'salt · halves': 'oos-…' }, a letter a case: ok, said, refused both ways, x a failure, - not judged
export function judgedOf(results) {
  const n = Math.max(...results.map((q) => q.k)) + 1, out = {};
  for (const { family, k, relations } of results) for (const [name, v] of Object.entries(relations)) (out[`${family} · ${name}`] ??= Array(n).fill('-'))[k] = typeof v === 'string' ? v[0] : 'x';
  return Object.fromEntries(Object.entries(out).map(([key, v]) => [key, v.join('')]));
}
// This run beside a summary: what fails and isn't listed (fresh), or three times as far (worse); what was judged there and isn't here, or passed and is now only said
// or refused (lost: a judge that judges less finds less); and what failed there and passes (mended: passes, not merely is gone)
export function beside(saved, judged, failures) {
  const known = saved.failures, at = (id) => { const [, family, k, name] = /^(\S+) (\d+) · (.*)$/.exec(id); return judged[`${family} · ${name}`]?.[+k]; }, lost = [];
  for (const [key, was] of Object.entries(saved.judged)) [...was].forEach((v, k) => { const now = judged[key]?.[k] ?? '-', [family, name] = key.split(/ · (.*)/); if ((v === 'o' && /[sr-]/.test(now)) || (v !== '-' && now === '-') || (/[sx]/.test(v) && now === 'r')) lost.push(`${family} ${k} · ${name}: ${{ '-': 'not judged', s: 'said', r: 'refused' }[now]}`); });
  return { lost, fresh: failures.filter((f) => !(f.id in known)), worse: failures.filter((f) => f.id in known && !(f.gap <= 3 * known[f.id])), mended: Object.keys(known).filter((id) => /[os]/.test(at(id) ?? '-')) };
}

// --- run
if (process.argv[1] && resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  const argv = process.argv.slice(2), flag = (name, or) => { const k = argv.indexOf(`--${name}`); return k < 0 ? or : argv[k + 1]; }, has = (name) => argv.includes(`--${name}`);
  const file = new URL('./carry.json', import.meta.url), saved = has('check') ? JSON.parse(readFileSync(file, 'utf8')) : null, N = +flag('n', saved?.n ?? 40), jobs = +flag('jobs', 1), from = +flag('from', 0), words = argv.filter((a, k) => !a.startsWith('--') && !['--n', '--from', '--jobs', '--tree', '--shard'].includes(argv[k - 1]));
  const tree = flag('tree'), { compile } = await import(tree ? pathToFileURL(resolve(tree, 'src/index.js')).href : '../src/index.js');
  if (words.length > 1) { const v = runCase(compile, words[0], +words[1], true); console.log(JSON.stringify(v, null, 1)); process.exit(0); }
  const names = words.length ? [words[0]] : Object.keys(families), cases = names.flatMap((f) => Array.from({ length: N }, (_, k) => [f, from + k]));
  let results = [];
  if (flag('shard')) { const [a, b] = flag('shard').split('/').map(Number); for (const [k, [f, i]] of cases.entries()) if (k % b === a) process.stdout.write(`${JSON.stringify(runCase(compile, f, i))}\n`); process.exit(0); }
  const t0 = performance.now();
  if (jobs > 1) results = (await Promise.all(Array.from({ length: jobs }, (_, a) => new Promise((done, fail) => { let text = ''; const p = spawn(process.execPath, [fileURLToPath(import.meta.url), ...words, '--n', String(N), '--from', String(from), '--shard', `${a}/${jobs}`, ...(tree ? ['--tree', tree] : [])], { stdio: ['ignore', 'pipe', 'inherit'] }); p.stdout.on('data', (d) => { text += d; }); p.on('close', (code) => (code ? fail(new Error(`a worker ended with ${code}`)) : done(text.trim().split('\n').map((l) => JSON.parse(l))))); })))).flat().sort((a, b) => names.indexOf(a.family) - names.indexOf(b.family) || a.k - b.k);
  else results = cases.map(([f, k]) => runCase(compile, f, k));
  const tally = {}, failures = [], skipped = results.filter((q) => q.skipped);
  for (const { family, k, edit, state, relations } of results) for (const [name, v] of Object.entries(relations)) {
    const key = `${family} · ${name.replace(/^cold: .*/, 'cold')}`, t = (tally[key] ??= { of: 0, ok: 0, said: 0, refused: 0 });
    t.of++; if (typeof v === 'string') t[v]++; else failures.push({ id: `${family} ${k} · ${name}`, edit, state, ...v, gap: Number.isFinite(v.gap) ? Number(v.gap.toPrecision(3)) : 'refused or threw' });
  }
  const wide = Math.max(...Object.keys(tally).map((q) => q.length));
  for (const [key, t] of Object.entries(tally)) console.log(`${key.padEnd(wide)}  ${String(t.ok).padStart(4)} / ${t.of}${t.said ? `  ${t.said} said` : ''}${t.refused ? `  ${t.refused} refused both ways` : ''}`);
  const dead = names.filter((f) => results.every((q) => q.family !== f || q.skipped));
  console.log(`\n${failures.length} failures in ${new Set(failures.map((f) => f.id.split(' · ')[0])).size} of ${results.length} cases, ${skipped.length} skipped, ${((performance.now() - t0) / 1000).toFixed(0)} s`);
  if (has('skips')) for (const q of skipped) console.log(`  ${q.family} ${q.k}: ${q.skipped}`);
  const line = (f) => `  ${f.id} (${f.edit}, ${f.state}): ${f.gap}: ${f.what}`;
  if (dead.length) { console.log(`Families none of whose cases ran, so nothing in them is judged: ${dead.join(', ')}`); process.exitCode = 1; }
  if (saved) {
    const { lost: all, worse, fresh, mended } = beside(saved, judgedOf(results), failures), lost = all.filter((q) => names.includes(q.split(' ')[0]));
    if (mended.length) console.log(`Passing now, failing in bench/carry.json (save the summary): ${mended.join('; ')}`);
    if (lost.length) { console.log(`Judged in bench/carry.json, and not here, or no longer ok:\n  ${lost.join('\n  ')}`); process.exitCode = 1; }
    if (worse.length) { console.log(`Three times what the summary has, or more:\n${worse.map(line).join('\n')}`); process.exitCode = 1; }
    if (fresh.length) { console.log(`New failures:\n${fresh.map(line).join('\n')}`); process.exitCode = 1; } else console.log("No failures beyond bench/carry.json's.");
  } else if (failures.length) console.log(`Failures (rerun one: npm run carry -- <family> <case>), the largest first:\n${failures.sort((a, b) => (Number.isFinite(+b.gap) ? +b.gap : 1e9) - (Number.isFinite(+a.gap) ? +a.gap : 1e9)).map(line).join('\n')}`);
  if (has('save') && !dead.length) { writeFileSync(file, `${JSON.stringify({ n: N, judged: judgedOf(results), failures: Object.fromEntries(failures.map((f) => [f.id, f.gap]).sort(([a], [b]) => (a < b ? -1 : 1))) }, null, 1)}\n`); console.log('Saved bench/carry.json'); }
  process.exit();
}
