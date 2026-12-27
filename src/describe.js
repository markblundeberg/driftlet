// describe(def) for driftlet/kit: a readable summary of a 2.0 definition (1.x's src/describe.js on
// 2.0's spelling), with warnings for numbers that look like unit slips and for double layers the grid
// won't resolve. Heuristics only: a warning is a prompt to check, never an error.
//
// CONTRACT
//
// describe(def) → a string of lines (a second argument is refused: it takes no options). It compiles def first (compile(def)), so a definition 2.0 refuses
// throws its DefinitionError. Then: '<n> regions, <total length>, <nodes> nodes, T = <T> K'; the
// geometry where it isn't planar; the species with their charges; each region (its material, length,
// ε_r or 'strictly neutral', its fixed charge (donor- or acceptor-like per cm³ where e⁻ or h⁺ live,
// else mol/m³; graded: its two ends'), its Debye length from Σz²c over what c0 lists, the carriers its
// doping leaves, and, given no c0, the bath at its end or a port's in it, with its end cells where a
// double layer forms there, and its cell count; a conductor its carrier and σ); each face
// ('same material' where nothing is set there; else its structure, a capacitance's C and zeroCharge (one given
// against a reference electrode with the V − φ it comes to),
// a dipole, a diffuse layer's ε_r and sides, the species it passes by a law or blocks (and then those it passes freely), its reactions
// and their kinetics, its gates); each contact (its drive, its terminal, what it exchanges, its φ law,
// and for a bath read through a reference ion where the bath's φ sits against its terminal: its SHE
// level where H⁺ is in it), each port; the bulk reactions and where they run; each light; time scales
// (dielectric relaxation ε/σ, σ = F²Σz²Dc/RT over the same amounts, each doped layer's two carriers at np = n_i²; diffusion L²/D); and warnings: the definition's own (compile's), its
// unit slips (unitWarnings), a Debye length below atomic size or finer than the end cells beside a
// double layer, and a contact's outside out of equilibrium with a bulk reaction that runs there (which
// then runs at the contact for ever, a current at zero bias).
import { compile, internalsOf } from './api.js';
import { EPS0, FARADAY, AVOGADRO } from './constants.js';
import { unitWarnings } from './unit-warnings.js';
import { siliconMobilityWarnings } from './api-definition.js';
import { isObj, KitError } from './kit-error.js';
import { written } from './plain-words.js';

// a two-state law's parameters in words (constitutive.js saturating)
const saturatingText = (s) => s.vmax === 0 ? 'two-state, switched off (vmax 0)' : `two-state, saturating at ${num(s.vmax)} forward and ${num(s.vmaxReverse ?? s.vmax)} backward mol/(m²·s)${isObj(s.K) ? `, K ${Object.entries(s.K).map(([k, v]) => `${k} ${num(v)}`).join(', ')} mol/m³` : ''}`;

function si(v, unit) {
  if (v === 0 || !Number.isFinite(v)) return `${v} ${unit}`;
  const prefixes = [[1e9, 'G'], [1e6, 'M'], [1e3, 'k'], [1, ''], [1e-3, 'm'], [1e-6, 'µ'], [1e-9, 'n'], [1e-12, 'p'], [1e-15, 'f']];
  const a = Math.abs(v), [f, p] = prefixes.find(([x]) => a >= x * 0.9995) ?? prefixes.at(-1);
  return `${+(v / f).toPrecision(3)} ${p}${unit}`;
}
const num = (v) => (Math.abs(v) >= 1e4 || (Math.abs(v) < 1e-2 && v !== 0) ? v.toExponential(2) : String(+v.toPrecision(3)));
// a metal's zero charge: V − φ, or its potential against a reference, { E, vs }, and the V − φ compile made of it (the gap beside the metal's plane holds it)
const zeroCharge = (z, { planes, gaps }) => {
  if (!isObj(z)) return `${num(z)} V`;
  const { equation, ion, at } = z.vs, left = planes[0].name === 'metal';
  return `${num(z.E)} V against ${equation ?? (ion ? `the ${ion} electrode` : 'its couple')} at ${Object.entries(at).map(([name, c]) => `${name} ${num(c)}`).join(', ')} mol/m³ (V − φ ${num(left ? -gaps[1].dipole : gaps.at(-2).dipole)} V)`;
};
const perCm3 = (c) => `${(c * AVOGADRO * 1e-6).toExponential(2)} cm⁻³`;
const linkType = (l) => (typeof l === 'string' ? l : l?.G === 0 || l?.P === 0 ? 'blocked' : l?.type);
// the largest of f over a list, as a loop (a spread of a list the grid sets into Math.max overflows the
// stack past ~1e5: test/guards.test.js)
function maxOf(xs, f = (x) => x, from = -Infinity) {
  let m = from, k = 0;
  for (const x of xs) { const v = f(x, k++); if (v > m) m = v; }
  return m;
}

function drive(c, planar) {
  const v = (x) => (isObj(x) ? 'a waveform' : num(x));
  if (c?.I !== undefined && c.I !== null) return `driven at I = ${v(c.I)} ${planar ? 'A/m²' : 'A'}`;
  if (c?.R) return `a source of ${v(c.V ?? 0)} V behind R = ${num(c.R)} ${planar ? 'Ω·m²' : 'Ω'}`;
  return `held at ${v(c?.V ?? 0)} V`;
}

/**
 * A readable summary of a definition, compiled first (a definition 2.0 refuses throws its
 * DefinitionError), with warnings for likely unit slips and unresolved double layers.
 * @overload
 * @param {import('./types.js').Definition} def
 * @returns {string}
 */
/** @param {any} def */
export function describe(def) {
  // (it takes no options: a second argument was dropped silently)
  if (arguments.length > 1) throw new KitError('describe(def) takes the definition alone (a device\'s is dev.definition)');
  const dev = compile(def), { model, meta } = internalsOf(dev), { spec } = model, full = dev.definition;
  const { species, materials, regions, grid } = spec, RT = model.RT, planar = !(spec.geometry?.type && spec.geometry.type !== 'planar');
  const lines = [], times = [];
  const warnings = [
    ...meta.warnings.filter((w) => !w.code.startsWith('units.')).map(written),
    ...unitWarnings(def).map(written),
    // (the author's caution, not a result's warning: it holds for the device, and a learner's page
    // that prints r.warnings would carry it on every move)
    ...siliconMobilityWarnings(meta.merged).map(written),
  ];
  const total = grid.x[grid.x.length - 1] - grid.x[0];
  lines.push(`${regions.length} region${regions.length > 1 ? 's' : ''}, ${si(total, 'm')}, ${grid.x.length} nodes, T = ${model.T} K`);
  if (!planar) {
    const geo = spec.geometry;
    lines.push(`geometry: ${geo.type === 'profile' ? `a cross-section from ${num(-maxOf(grid.area, (a) => -a))} to ${num(maxOf(grid.area))} m²` : `${geo.type} shells, r = ${si(geo.r0, 'm')} + x${geo.type === 'cylindrical' ? ' (per metre of length)' : ''}`}; currents and fluxes are totals through it (A, mol/s)`);
  }
  lines.push(`species: ${species.map((sp) => `${sp.name} (z = ${sp.z > 0 ? '+' : ''}${sp.z})`).join(', ')}`);

  lines.push('regions:');
  const doubleAt = (r, side) => {
    // a double layer forms at a face that isn't uncharged, and at a pinned or capacitive contact
    if (side === 'left' ? r === 0 : r === regions.length - 1) return ['pinned', 'capacitive'].includes(spec.contacts[side]?.phi?.type);
    const fc = spec.faces[side === 'left' ? r - 1 : r];
    // (a pn junction's face too: its depletion layer is a double layer, 1.x's rule)
    return !!fc && fc.structure !== 'neutral';
  };
  regions.forEach((reg, r) => {
    const mat = materials[reg.material], a = grid.regionStart[r], b = grid.regionEnd[r];
    const head = `  ${reg.name} [${mat.name}] ${si(reg.length, 'm')}`;
    if (mat.conductor) {
      lines.push(`${head}: conductor, ${species[mat.conductor.species].name} at ${num(mat.conductor.sigma)} S/m`);
      return;
    }
    // (a device holding no charge anywhere: its φ decouples, whatever ε, definition.js uncharged)
    const parts = [mat.decoupled ? `εr ${mat.decoupled}, but nothing in the device is charged, so φ decouples: it isn't solved for, and r.phi reads NaN` : mat.epsr > 0 ? `εr ${mat.epsr}` : mat.phiFree ? 'strictly neutral (ε = 0), its species all neutral: no φ (r.phi reads NaN)' : 'strictly neutral (ε = 0)'];
    const doped = species.some((sp, i) => mat.present[i] && (sp.name === 'e-' || sp.name === 'h+'));
    const fixedText = (Q) => {
      const X = Math.abs(Q) / FARADAY;
      return Q === 0 ? '0' : doped ? `${Q > 0 ? 'donor-like' : 'acceptor-like'} ${perCm3(X)}` : `${Q > 0 ? '+' : '−'}${num(X)} mol/m³`;
    };
    const fixedAt = (g) => (reg.fixedProfile ? interp(reg.fixedProfile, grid.x[g]) : reg.fixedCharge);
    if (reg.fixedProfile) parts.push(`fixed charge graded, ${fixedText(fixedAt(a))} to ${fixedText(fixedAt(b))}`);
    else if (reg.fixedCharge) parts.push(`fixed charge ${fixedText(reg.fixedCharge)}`);
    // the screening concentration: Σz²c over what c0 lists, plus what the fixed charge leaves unbalanced
    // (a doped layer's carriers, which c0 doesn't list); and the conductivity's Σz²Dc with them
    const Ds = (i) => (reg.grade?.[i]?.D ? Array.from(reg.grade[i].D.values) : [mat.D[i]]), Dof = species.map((_, i) => (mat.present[i] ? maxOf(Ds(i), undefined, 0) : 0));
    let zzDc = 0, zzc = 0, q = (reg.fixedProfile ? Math.max(Math.abs(fixedAt(a)), Math.abs(fixedAt(b))) * Math.sign(fixedAt(a) || fixedAt(b)) : reg.fixedCharge) / FARADAY;
    species.forEach((sp, i) => {
      if (!mat.present[i]) return;
      const c = Number.isFinite(reg.c0?.[i]) ? reg.c0[i] : reg.c0Profile?.[i] ? maxOf(grid.x.slice(a, b + 1), (x) => reg.c0Profile[i].at(x)) : 0;
      zzc += sp.z * sp.z * c;
      zzDc += sp.z * sp.z * Dof[i] * c;
      q += sp.z * c;
    });
    zzc += Math.abs(q);
    const [n, p] = ['e-', 'h+'].map((name) => species.findIndex((sp, i) => sp.name === name && mat.present[i] && !Number.isFinite(reg.c0?.[i]) && !reg.c0Profile?.[i]));
    if (n >= 0 && p >= 0) {
      const root = Math.sqrt((q / 2) * (q / 2) + mat.cRef[n] * mat.cRef[p] * Math.exp(-(mat.mu0[n] + mat.mu0[p]) / RT));
      zzDc += Dof[n] * (root + q / 2) + Dof[p] * (root - q / 2);
    } else zzDc += Math.abs(q) * maxOf(species, (sp, i) => (sp.z * q < 0 ? Math.abs(sp.z) * Dof[i] : 0), 0);
    // with no c0, the bath at its end or a port's in it
    if (zzc === 0) {
      const baths = [];
      if (r === 0 && full.contacts?.left?.bath?.c) baths.push(full.contacts.left.bath.c);
      if (r === regions.length - 1 && full.contacts?.right?.bath?.c) baths.push(full.contacts.right.bath.c);
      for (const p of Object.values(full.ports ?? {})) if (p?.bath?.c && p.region === reg.name) baths.push(p.bath.c);
      for (const c of baths) {
        let z2 = 0, z2D = 0;
        for (const [name, v] of Object.entries(c)) {
          const i = species.findIndex((sp) => sp.name === name);
          if (i >= 0 && mat.present[i] && Number.isFinite(v)) { z2 += species[i].z * species[i].z * v; z2D += species[i].z * species[i].z * Dof[i] * v; }
        }
        if (z2 > zzc) [zzc, zzDc] = [z2, z2D];
      }
    }
    const Dmin = -maxOf(species, (sp, i) => (mat.present[i] ? maxOf(Ds(i), (d) => (d > 0 ? -d : -Infinity)) : -Infinity));
    if (mat.epsr > 0 && zzc > 0) {
      const lambda = Math.sqrt((mat.epsr * EPS0 * RT) / (FARADAY * FARADAY * zzc));
      const hEnd = Math.max(doubleAt(r, 'left') ? grid.segLength[a] : 0, doubleAt(r, 'right') ? grid.segLength[b - 1] : 0);
      parts.push(`Debye length ${si(lambda, 'm')}${hEnd > 0 ? ` (end cells ${si(hEnd, 'm')})` : ''}`);
      if (lambda < 2e-10) warnings.push(`${reg.name}: a Debye length of ${si(lambda, 'm')} is below atomic size, where a continuum double layer means little; consider epsr: 0 (strict neutrality)`);
      else if (hEnd > lambda) warnings.push(`${reg.name}: end cells of ${si(hEnd, 'm')} are coarser than the Debye length, ${si(lambda, 'm')}; a double layer there won't be resolved (grid.hmin)`);
      if (zzDc > 0) times.push(`  dielectric relaxation in ${reg.name}: ~${si((mat.epsr * EPS0 * RT) / (FARADAY * FARADAY * zzDc), 's')}`);
    }
    if (Number.isFinite(Dmin)) times.push(`  diffusion across ${reg.name}: L²/D up to ${si((reg.length * reg.length) / Dmin, 's')}`);
    lines.push(`${head}: ${parts.join(', ')}; ${b - a} cells`);
  });

  if (regions.length > 1) {
    lines.push('faces:');
    spec.faces.forEach((fc, f) => {
      const L = regions[f], R = regions[f + 1], given = full.interfaces?.[fc.name] ?? {};
      const [left, right] = fc.name.split('|').map((s) => s.trim());
      const label = `${left} | ${right}`;
      if (L.material === R.material && fc.structure === 'pinned' && !(fc.dipole) && !(fc.reactions ?? []).length && given.species === undefined && given.gates === undefined) {
        lines.push(`  ${label}: same material`);
        return;
      }
      // (two strictly neutral regions of one material meet at a Donnan face by default, a free jump in
      // φ̂ that each side's charge sets: with the same fixed charge either side it is no jump at all,
      // and the face is the material continuing, not "donnan";
      // with different fixed charge, a Donnan potential, said so)
      if (L.material === R.material && fc.structure === 'donnan' && given.species === undefined && given.gates === undefined && given.phi === undefined && given.planes === undefined) {
        const same = !L.fixedProfile && !R.fixedProfile && (L.fixedCharge ?? 0) === (R.fixedCharge ?? 0);
        lines.push(`  ${label}: same material${same ? '' : ', its fixed charge different either side: a Donnan face (φ jumps by the Donnan potential the two charges set)'}`);
        return;
      }
      const cap = given.capacitance;
      const law = fc.structure === 'capacitive' || fc.structure === 'conductor' ? (cap ? `capacitive, C = ${num(cap.C)} F/m²${cap.zeroCharge !== undefined ? `, zeroCharge ${zeroCharge(cap.zeroCharge, fc)}` : ''}` : fc.structure) : fc.structure;
      const align = fc.structure !== 'conductor' && Number.isFinite(fc.dipole) && fc.dipole !== 0 ? `, dipole ${num(fc.dipole)} V` : '';
      const neutralSide = (reg) => !materials[reg.material].conductor && !(materials[reg.material].epsr > 0);
      const sides = isObj(given.diffuse) ? [neutralSide(L) && L.name, neutralSide(R) && R.name].filter(Boolean) : [];
      const diffuse = isObj(given.diffuse) ? `; a diffuse layer below the grid (Gouy–Chapman, εr ${num(given.diffuse.epsr)})${sides.length ? ` on the ${sides.join(' and ')} side${sides.length > 1 ? 's' : ''}` : ''}` : '';
      const blocked = species.filter((sp, i) => linkType(fc.links[i]) === 'blocked' && materials[L.material].present[i] && materials[R.material].present[i]).map((sp) => sp.name);
      // (what crosses as if no face were there, said beside what doesn't)
      const free = species.filter((sp, i) => linkType(fc.links[i]) === 'equilibrium').map((sp) => sp.name);
      const lawsOf = species.flatMap((sp, i) => {
        const l = fc.links[i], t = linkType(l);
        return t === 'permeability' ? [`${sp.name} ${num(l.P)} m/s`] : t === 'conductance' ? [`${sp.name} ${num(l.G)} S/m²`] : [];
      });
      // (Butler–Volmer passes all n electrons of the equation in one step, its exponent α·n: with α left at 0.5, four climb a decade every 30 mV,
      // where a mechanism's measured slope is often 40 to 120)
      const steep = (rx, made) => {
        const n = (made?.nu ?? []).reduce((sum, { i, nu, plane }) => (plane === 'metal' ? sum + Math.abs(nu * species[i].z) : sum), 0), decade = (Math.LN10 * RT) / FARADAY;
        if (!(n > 1)) return '';
        const alpha = rx.alpha ?? 0.5, slope = (a) => (a > 0 ? `${num((1000 * decade) / (a * n))} mV/decade` : 'no slope');
        if (rx.alpha === undefined) warnings.push(`interfaces['${left}|${right}'], ${rx.equation}: its ${num(n)} electrons pass in one step at the default alpha, 0.5, so the current climbs a decade every ${num((1000 * decade) / (0.5 * n))} mV. A measured Tafel slope b, in V per decade, gives alpha = ${num(decade / n)}/b for the direction as written: ${num(decade / (0.12 * n))} for 120 mV`);
        return `, ${num(n)} electrons in one step: ${slope(alpha)} as written, ${slope(1 - alpha)} back`;
      };
      const kinetics = (rx, k) => (rx.k0 === 0 ? ' (switched off, k0 0)' : rx.srh ? ' (SRH)' : isObj(rx.saturating) ? ` (${saturatingText(rx.saturating)})` : rx.lambda !== undefined ? ` (Marcus–Hush–Chidsey, λ ${num(rx.lambda / FARADAY)} eV)` : rx.k0 !== undefined ? ` (Butler–Volmer, k0 ${num(rx.k0)} mol/(m²·s), α ${rx.alpha ?? 0.5}${steep(rx, fc.reactions?.[k])})` : '');
      const rx = (given.reactions ?? []).map((x, k) => (x.equation ?? '?') + kinetics(x, k));
      const gates = Object.keys(given.gates ?? {});
      lines.push(`  ${label}: ${law}${align}${diffuse}${lawsOf.length ? `; crossing by a law: ${lawsOf.join(', ')}` : ''}${blocked.length ? `; blocked: ${blocked.join(', ')}` : ''}${free.length && (lawsOf.length || blocked.length) ? `; crossing freely: ${free.join(', ')}` : ''}${rx.length ? `; reactions: ${rx.join('; ')}` : ''}${gates.length ? `; gates: ${gates.join(', ')}` : ''}`);
    });
  }

  lines.push('contacts:');
  for (const side of ['left', 'right']) {
    const ct = spec.contacts[side], given = full.contacts?.[side];
    if (!ct || !given) {
      lines.push(`  ${side}: sealed (nothing crosses)`);
      continue;
    }
    const linked = species.filter((_, i) => linkType(ct.links[i]) !== 'blocked').map((sp) => sp.name);
    const bath = given.bath;
    const ions = bath && Object.keys(bath.c).some((name) => species.find((sp) => sp.name === name)?.z); // (one of molecules alone reads no voltage)
    const term = !bath || ions ? (bath?.reference === 'phi' ? ' (terminal: the bath φ)' : Number.isInteger(ct.terminal) ? ` (terminal ${species[ct.terminal].name})` : '') : ''; // (null, no terminal: null >= 0 is true)
    let she = '';
    if (ions && bath.reference !== 'phi') {
      // the bath's φ against its terminal: V − base, base its reference ion's level at φ = 0 less the
      // electrode's and the bath's offsets (as api-definition.js bathContact reads it)
      const end = regions[side === 'left' ? 0 : regions.length - 1], mat = materials[end.material];
      // (read off the link of the ion it holds the most of, which compile made: its electrode at the device's T, and what a trace changed, in it)
      const level = (k) => (mat.mu0[k] + RT * Math.log(bath.c[species[k].name] / mat.cRef[k])) / (species[k].z * FARADAY), most = (k) => bath.c[species[k].name] ?? 0;
      const k = species.map((_, g) => g).filter((g) => species[g].z && most(g) > 0 && typeof ct.links[g]?.offset === 'number').sort((a, b) => most(b) - most(a))[0];
      const plainly = k !== undefined && !bath.material && !full.materials?.[mat.name]?.statistics && !full.materials?.[mat.name]?.maxwellStefan && full.regions[side === 'left' ? 0 : regions.length - 1].grade === undefined;
      const base = plainly ? level(k) - ct.links[k].offset : NaN;
      const h = species.findIndex((sp) => sp.name === 'H+');
      const at = (d) => (Math.abs(d) < 5e-4 ? 'V' : `V ${d < 0 ? '−' : '+'} ${Math.abs(d).toFixed(3)} V`);
      if (Number.isFinite(base)) she = h >= 0 && bath.c['H+'] !== undefined ? `; the bath's SHE level is at ${at(-base + mat.mu0[h] / FARADAY)}` : `; the bath's φ is at ${at(-base)} (on the usual tables' μ°, where μ°_H⁺ = 0, that's its SHE level)`;
    }
    lines.push(`  ${side}: ${bath && !ions ? 'a reservoir of molecules' : drive(ct, planar)}${term}; ${linked.length ? `exchanges ${linked.join(', ')}` : 'exchanges nothing'}; φ ${ct.phi?.type === 'none' ? (materials[regions[side === 'left' ? 0 : regions.length - 1].material].conductor ? 'of its metal' : 'none (nothing charged there)') : ct.phi?.type}${ct.phi?.type === 'pinned' ? ` at zeroCharge ${ct.phi.zeroCharge.toFixed(4)} V${ct.phi.plan ? " (the end's neutral alignment, computed)" : ''}` : ''}${she}`);
    // An outside out of equilibrium with a reaction that runs at the contact runs there for ever.
    const endMat = regions[side === 'left' ? 0 : regions.length - 1].material;
    spec.reactions.forEach((rx, k) => {
      if (!(rx.kf?.[endMat] > 0)) return;
      const levelOf = (i) => {
        const l = ct.links[i];
        if (linkType(l) !== 'equilibrium') return NaN;
        return species[i].z === 0 ? l.mu : Number.isFinite(l.offset) ? species[i].z * FARADAY * l.offset : NaN;
      };
      const parts = (rx.nu ?? []).map((p) => [p.i ?? p.species, p.nu]);
      const A = (rx.fixedA ?? 0) - parts.reduce((s, [i, nu]) => s + nu * levelOf(i), 0) / RT;
      if (Number.isFinite(A) && Math.abs(A) > 1e-3) warnings.push(`contacts.${side}: the outside isn't in equilibrium with bulkReactions[${k}] (${rx.equation ?? rx.path}; A = ${num(A)} RT there), so it runs at the contact for ever, a current even at zero bias. Unless that's meant (a source), give the outside a composition in equilibrium with it (H⁺ and OH⁻ at √K_w, say)`);
    });
  }
  for (const [name, p] of Object.entries(full.ports ?? {})) {
    if (!isObj(p)) continue;
    lines.push(`  port ${name}: ${drive(p, planar)}, in ${p.region}${Array.isArray(p.window) ? ` from ${si(p.window[0], 'm')} to ${si(p.window[1], 'm')}` : ''}`);
    if ((p.reactions ?? []).length) lines.push(`    an electrode spread through the window, ${typeof p.area === 'number' ? `${num(p.area)} m²` : 'a profile of m²'} of it per m³, reacting:`);
    for (const rx of p.reactions ?? []) lines.push(`      ${rx.equation}: ${rx.k0 === 0 ? 'switched off (k0 0)' : isObj(rx.saturating) ? saturatingText(rx.saturating) : `k0 ${num(rx.k0)} mol/(m²·s), ${rx.lambda !== undefined ? `Marcus–Hush–Chidsey, λ ${num(rx.lambda / FARADAY)} eV` : `α ${rx.alpha ?? 0.5}`}`}`);
    if (isObj(p.capacitance)) lines.push(`    a capacitance of ${num(p.capacitance.C)} F/m² through the window${p.capacitance.zeroCharge !== undefined ? ` (zero charge at ${num(p.capacitance.zeroCharge)} V)` : ''}`);
  }
  if (spec.reactions.length) {
    lines.push('bulk reactions:');
    full.bulkReactions?.forEach((rx) => lines.push(`  ${rx.equation}${rx.srh ? ' (SRH)' : rx.auger ? ' (Auger)' : ''} in ${Object.keys(rx.kf ?? rx.srh ?? rx.auger ?? {}).map((m) => rx.kf?.[m] === 0 ? `${m} (switched off)` : m).join(', ')}`));
  }
  if (isObj(full.light) && Object.keys(full.light).length) {
    lines.push('light:');
    for (const [name, lt] of Object.entries(full.light)) {
      lines.push(isObj(lt.alpha) ? `  ${name}: ${num(lt.flux)} mol/(m²·s) of photons, α ${Object.entries(lt.alpha).map(([m, a]) => `${num(a)} /m in ${m}`).join(', ')} (Beer–Lambert${Object.keys(lt.alpha).length > 1 ? ', one beam' : ''})`
        : `  ${name}: in ${lt.material}, ${lt.rate !== undefined ? `a uniform ${num(lt.rate)} mol/(m³·s)` : `${num(lt.flux)} mol/(m²·s) of photons, α ${num(lt.alpha)} /m (Beer–Lambert)`}`);
    }
  }
  if (times.length) { lines.push('time scales:'); for (const t of times) lines.push(t); }
  if (warnings.length) { lines.push('warnings:'); for (const w of warnings) lines.push(`  ${w}`); }
  return lines.join('\n');
}

// a table { x, values } at x, linear between its points, its ends held beyond
function interp(p, x) {
  const xs = p.x, vs = p.values;
  if (x <= xs[0]) return vs[0];
  if (x >= xs[xs.length - 1]) return vs[vs.length - 1];
  let k = 0;
  while (xs[k + 1] < x) k++;
  return vs[k] + ((vs[k + 1] - vs[k]) * (x - xs[k])) / (xs[k + 1] - xs[k]);
}
