// Warnings for numbers in a 2.0 definition that look like unit slips (1.x's src/describe.js
// unitWarnings, on 2.0's spelling), for the kit.
//
// CONTRACT
//
// unitWarnings(def) → [{ code, message, fix, where }]: each a number that looks like a unit slip, where
// its path in the definition as written (library[k].materials.Si.species.e-.D, regions[0].donors,
// interfaces["Pt|water"].capacitance.C, contacts.left.bath.c.Na+, ports.WE.area), message what the number is, fix that path,
// ': ', and the unit meant (the kit's units helper that converts), code 'units.' and the
// quantity (T, concentration, D, mu0, epsr, conductivity, length, charge, capacitance, k0, lambda,
// area, V, flux). Heuristics only: a warning is a prompt to check, never an error, and nothing in the
// definition is refused (a malformed definition is compile's to refuse; what isn't where it's looked
// for is passed over); a second argument is, a KitError (it takes no options). SI is K, m, mol/m³, J/mol, m²/s, F/m², C/m³, mol/(m²·s). The thresholds are 1.x's: T < 60 K
// or > 5000 K; a concentration (cRef, c0, a bath's, donors, acceptors, SRH's n₁) over 1e6 mol/m³
// (1000 M: a per-cm³ number typed in); D > 1 m²/s (including a region's grade), an ion's material D
// (charged, not e⁻ or h⁺) > 1e-7; μ° ≠ 0
// under 2000 J/mol (eV or kJ/mol typed in) or over 1e7; ε_r in (0, 1); a conductivity over 1e9 S/m;
// a length of 1 m or more (1.x's was over 1 m: 1 typed for 1 µm went by) or under 1e-10 m; a fixed
// charge over 1e10 C/m³, or one whose number is like the ions' (within 100×) and whose charge is under a thousandth of theirs (mol/m³ typed in); a capacitance over 10 F/m², a membrane's (with species crossing it by G or P,
// or gates) over 0.1 F/m² (µF/cm² typed in; new in 2.0); an
// electrode reaction's k0 over 10 mol/(m²·s) (only where e⁻ takes part, at a face with a conductor
// on a side or sides unknown: a splitting exciton's k0 is a velocity times cRef); λ in (0, 1000)
// J/mol (eV typed in); a port's area in (0, 100) m²/m³ (cm²/cm³ typed in); a terminal's V over 50 V.
// Hodgkin and Huxley's gates (by their voltages) at rates for another temperature than the device's (code 'units.gates', on every result too: a T changed alone leaves them).
// A light source's flux over 10 mol/(m²·s) (about 1400 suns by AM1.5G photon count).
import { FARADAY, AVOGADRO } from './constants.js';
import { isObj, KitError } from './kit-error.js';
import { solarPhotonFlux, SILICON_ALPHAS } from './sunlight.js';
import { HH_T, HH_GATES } from './hh.js';
import { powr } from './pow.js';
import { coded } from './plain-words.js';

const fmt = (v) => (Math.abs(v) >= 1e4 || (Math.abs(v) < 1e-2 && v !== 0) ? v.toExponential(2) : String(+v.toPrecision(3)));
const isNum = (v) => typeof v === 'number' && Number.isFinite(v);
const isTable = (v) => isObj(v) && Array.isArray(v.values);
const largest = (v) => (isTable(v) ? v.values.reduce((m, y) => (isNum(y) ? Math.max(m, Math.abs(y)) : m), -Infinity) : isNum(v) ? Math.abs(v) : NaN);
const key = (k) => (/^[A-Za-z_$][\w$]*$/.test(k) ? `.${k}` : `[${JSON.stringify(k)}]`);

function extremeDiffusivity(where, D) {
  return {
    code: 'units.D', where,
    message: `Currents and times are far off: something here spreads at ${fmt(D)} m²/s, faster than in any real material (silicon's electrons: 3.9e-3 m²/s), likely a slip in the page's units.`,
    fix: `${where}: if that number is in cm²/s, give units.cm2PerS(${Number(D.toPrecision(6))}).`,
    detail: `${where}: ${fmt(D)} m²/s is beyond any room-temperature material's (silicon's electrons: 3.9e-3 m²/s); D is m²/s (units.cm2PerS)`,
  };
}

function gradeDiffusivityWarnings(regions) {
  const out = [];
  regions.forEach((reg, r) => {
    for (const [s, sp] of Object.entries(reg?.grade?.species ?? {})) {
      const D = largest(sp?.D);
      if (D > 1) out.push(extremeDiffusivity(`regions[${r}].grade.species${key(s)}.D`, D));
    }
  });
  return out;
}

// The broad heuristics can flag deliberate choices, such as small μ° in a chosen gauge.
// Only extreme diffusivities from the merged definition go on every result, and gates at another temperature's rates (api.js).
export function extremeDiffusivityWarnings(def) {
  const out = [];
  for (const [m, mat] of Object.entries(def.materials)) {
    for (const [s, sp] of Object.entries(mat?.species ?? {})) {
      if (isNum(sp?.D) && sp.D > 1) out.push(extremeDiffusivity(`materials${key(m)}.species${key(s)}.D`, sp.D));
    }
  }
  return out.concat(gradeDiffusivityWarnings(def.regions));
}

/**
 * Silicon's sunlight (siliconSunlight's beams, known by their α) on a material stamped with another
 * semiconductor's data: one warning a material, for every result ('light.silicon').
 * @param {any} def the merged definition
 */
export function siliconLightWarnings(def) {
  const beams = {};
  for (const [name, lt] of Object.entries(isObj(def.light) ? def.light : {})) {
    const of = def.materials?.[lt?.material]?.data?.semiconductor;
    if (of && of !== 'Si' && SILICON_ALPHAS.includes(lt.alpha)) (beams[lt.material] ??= []).push(name);
  }
  return Object.entries(beams).map(([material, names]) => {
    const { 'e-': e, 'h+': h } = def.materials[material].species, gap = fmt((h.mu0 - e.mu0) / FARADAY);
    return {
      code: 'light.silicon', where: `light${key(names[0])}`, material, gap: Number(gap),
      message: `The photocurrent is wrong: the sunlight on '${material}' is silicon's, with photons down to 1.12 eV and silicon's absorption depths, but the gap here is ${gap} eV.`,
      fix: `Give it its own light: { material: '${material}', flux: solarPhotonFlux(${gap}), alpha }, alpha its absorption coefficient in 1/m.`,
      detail: `light ${names.join(', ')}: siliconSunlight()'s beams, fitted to silicon's absorption, in '${material}' (${def.materials[material].data.semiconductor} data, gap ${gap} eV). AM1.5G above that gap is ${fmt((FARADAY * solarPhotonFlux(Number(gap))) / 10)} mA/cm² of pairs, above silicon's ${fmt((FARADAY * solarPhotonFlux(1.12)) / 10)}`,
    };
  });
}

/**
 * Numbers in a definition that look like unit slips: each { code: 'units.<quantity>', message, fix, where }.
 * @overload
 * @param {import('./types.js').Definition} def
 * @returns {{ code: string, message: string, fix: string, where: string }[]}
 */
/** @param {any} def */
export function unitWarnings(def) {
  // (it takes no options: a second argument was dropped silently)
  if (arguments.length > 1) throw new KitError('unitWarnings(def) takes the definition alone (a device\'s is dev.definition)');
  if (!isObj(def)) return [];
  const out = [];
  // (what: 'A temperature of 20 K is …'; unit: what its number is in, and the helper that converts)
  const warn = (code, where, what, unit, likely = "a slip in the page's units") => out.push({ code: `units.${code}`, message: `${what}. Likely ${likely}.`, fix: `${where}: ${unit}.`, where });
  if (isNum(def.T) && def.T < 60) warn('T', 'T', `A temperature of ${def.T} K is very cold`, "T is in kelvin (if that's °C, add 273.15)");
  if (isNum(def.T) && def.T > 5000) warn('T', 'T', `A temperature of ${def.T} K is hotter than any device`, 'T is in kelvin');
  const conc = (where, c) => {
    if (c > 1e6) warn('concentration', where, `A concentration of ${fmt(c)} mol/m³ is over 1000 M`, 'concentrations are mol/m³ (units.molar, and units.perCm3 for carriers)');
  };
  // species and materials, at the top and in each library piece
  const pieces = [{ at: '', piece: def }, ...(Array.isArray(def.library) ? def.library.map((piece, k) => ({ at: `library[${k}]`, piece })) : [])].filter((p) => isObj(p.piece));
  const charges = new Map(), materials = {};
  for (const { piece } of pieces) for (const sp of Array.isArray(piece.species) ? piece.species : []) if (isObj(sp) && typeof sp.name === 'string') charges.set(sp.name, sp.z);
  for (const { at, piece } of pieces) {
    const pre = at ? `${at}.` : '';
    if (Array.isArray(piece.species)) piece.species.forEach((sp, i) => isObj(sp) && sp.cRef !== undefined && conc(`${pre}species[${i}].cRef`, sp.cRef));
    for (const [mname, mat] of Object.entries(isObj(piece.materials) ? piece.materials : {})) {
      if (!isObj(mat)) continue;
      materials[mname] = mat;
      const path = `${pre}materials${key(mname)}`;
      if (isNum(mat.epsr) && mat.epsr > 0 && mat.epsr < 1) warn('epsr', `${path}.epsr`, `A permittivity of ${mat.epsr} times vacuum's is below any material's`, 'epsr is relative to vacuum');
      if (mat.conductor?.conductivity > 1e9) warn('conductivity', `${path}.conductor.conductivity`, `A conductivity of ${fmt(mat.conductor.conductivity)} S/m is beyond any metal's (silver's is 6.3e7 S/m)`, 'conductivity is S/m');
      for (const [sname, sp] of Object.entries(isObj(mat.species) ? mat.species : {})) {
        if (!isObj(sp)) continue;
        const sp_ = `${path}.species${key(sname)}`, z = charges.get(sname);
        const ion = z !== undefined && z !== 0 && sname !== 'e-' && sname !== 'h+';
        if (isNum(sp.D) && sp.D > 1) out.push(extremeDiffusivity(`${sp_}.D`, sp.D));
        else if (ion && isNum(sp.D) && sp.D > 1e-7) warn('D', `${sp_}.D`, `${sname} spreads at ${fmt(sp.D)} m²/s, fast for an ion (H⁺ in water: 9.3e-9 m²/s)`, 'D is m²/s, so cm²/s needs units.cm2PerS');
        if (isNum(sp.mu0) && sp.mu0 !== 0 && Math.abs(sp.mu0) < 2000) warn('mu0', `${sp_}.mu0`, `The standard potential of ${sname}, ${sp.mu0} J/mol, is small for one`, 'mu0 is J/mol (kJ/mol × 1000, units.eV for per-particle energies, × F for volts)');
        if (Math.abs(sp.mu0) > 1e7) warn('mu0', `${sp_}.mu0`, `The standard potential of ${sname}, ${fmt(sp.mu0)} J/mol, is over 100 eV a particle`, 'mu0 is J/mol');
        if (sp.cRef !== undefined) conc(`${sp_}.cRef`, sp.cRef);
      }
    }
  }
  // SRH's n₁ is a concentration too (a value per cm³ typed in is 6e5 times too large)
  (Array.isArray(def.bulkReactions) ? def.bulkReactions : []).forEach((rx, k) => {
    for (const [m, law] of Object.entries(isObj(rx?.srh) ? rx.srh : {})) if (isObj(law) && law.n1 !== undefined) conc(`bulkReactions[${k}].srh${key(m)}.n1`, law.n1);
  });
  const regions = Array.isArray(def.regions) ? def.regions : [];
  // (the ions about, to weigh a fixed charge by: a region's, a bath's)
  const around = [...regions.map((g) => g?.c0), ...['left', 'right'].map((side) => def.contacts?.[side]?.bath?.c), ...Object.values(isObj(def.ports) ? def.ports : {}).map((p) => p?.bath?.c)].flatMap((c) => (isObj(c) ? Object.entries(c).filter(([n]) => charges.get(n)).map(([, v]) => largest(v)) : [])).filter(Number.isFinite).reduce((m, v) => Math.max(m, v), 0);
  const starts = [0];
  for (const reg of regions) starts.push(starts.at(-1) + (isObj(reg) && reg.length > 0 ? reg.length : 0));
  regions.forEach((reg, r) => {
    if (!isObj(reg)) return;
    const path = `regions[${r}]`;
    if (reg.length >= 1) warn('length', `${path}.length`, `A length of ${fmt(reg.length)} m is a metre or more`, 'lengths are m (units.um, units.nm)');
    if (reg.length > 0 && reg.length < 1e-10) warn('length', `${path}.length`, `A length of ${fmt(reg.length)} m is less than an atom's`, 'lengths are m');
    const q = largest(reg.fixedCharge);
    if (q > 1e10) warn('charge', `${path}.fixedCharge`, `A fixed charge of ${fmt(q)} C/m³ is over 6e22 charges per cm³`, 'fixedCharge is C/m³ (units.perCm3(N) * FARADAY)');
    if (q > 0 && q < 100 * around && q > 0.01 * around && q / FARADAY < 1e-3 * around) warn('charge', `${path}.fixedCharge`, `A fixed charge of ${fmt(q)} C/m³ is ${fmt(q / FARADAY)} mol/m³ beside ions at ${fmt(around)} mol/m³, too little to do anything`, `fixedCharge is C/m³, so ${fmt(q)} mol/m³ of fixed charge is ${fmt(q)} * FARADAY`);
    // (donors and acceptors are mol/m³ in 2.0: 1e17 typed for 1e17 cm⁻³ is 6e5 times too large)
    for (const k of ['donors', 'acceptors']) if (reg[k] !== undefined) conc(`${path}.${k}`, largest(reg[k]));
    for (const [sname, c] of Object.entries(isObj(reg.c0) ? reg.c0 : {})) conc(`${path}.c0${key(sname)}${isTable(c) ? '.values' : ''}`, largest(c));
  });
  // (a membrane, a capacitance with species crossing it or gates, is a lipid bilayer's 0.5–1 µF/cm²,
  // 0.005–0.01 F/m²: past 0.1 F/m² it is 1 µF/cm² typed as 1, which a 10 F/m² bar for a double layer
  // or a gate would let by)
  const membraneLike = (o) => isObj(o) && (Array.isArray(o.gates) ? o.gates.length > 0 : isObj(o.gates)) || (isObj(o?.species) && Object.values(o.species).some((l) => isObj(l) && (l.G !== undefined || l.P !== undefined || l.type === 'conductance' || l.type === 'permeability')));
  const capacitance = (where, C, membrane = false) => {
    if (C > 10) warn('capacitance', where, `A capacitance of ${fmt(C)} F/m² is over 1000 µF/cm²`, 'C is F/m² (units.uFperCm2)');
    else if (membrane && C > 0.1) warn('capacitance', where, `A membrane's capacitance of ${fmt(C * 100)} µF/cm² is large (a lipid bilayer's is about 1)`, 'C is F/m² (units.uFperCm2(1) is 0.01)');
  };
  const kinetics = (path, reactions) => {
    (Array.isArray(reactions) ? reactions : []).forEach((rx, k) => {
      if (!isObj(rx)) return;
      // (an exchange current only where electrons take part: an ion transfer's k0 can be large)
      const said = typeof rx.equation === 'string' ? rx.equation : isObj(rx.nu) ? Object.keys(rx.nu).join(' + ') : null;
      const electrons = said === null || /(^|[^\w])e-($|[^\w])/.test(said);
      if (rx.k0 > 10 && electrons) warn('k0', `${path}.reactions[${k}].k0`, `A rate constant of ${fmt(rx.k0)} mol/(m²·s) is an exchange current of ${fmt(rx.k0 * FARADAY)} A/m² an electron`, 'k0 is mol/(m²·s)');
      if (isNum(rx.lambda) && rx.lambda > 0 && rx.lambda < 1000) warn('lambda', `${path}.reactions[${k}].lambda`, `A reorganization energy of ${fmt(rx.lambda)} J/mol is ${fmt(rx.lambda / FARADAY)} eV`, 'lambda is J/mol (units.eV(0.5) for 0.5 eV)');
    });
  };
  // Hodgkin and Huxley's gates, known by their voltages: their rates say what temperature they are for
  const gated = (path, edited, o) => {
    if (!isObj(o?.gates) || !isNum(def.T)) return;
    const at = Object.entries(HH_GATES).flatMap(([k, g]) => ['alpha', 'beta'].flatMap((d) => { const r = o.gates[k]?.[d]; return isObj(r) && r.rate > 0 && Math.abs(r.midpoint - g[d].midpoint) < 1e-9 && Math.abs(r.scale - g[d].scale) < 1e-9 ? [HH_T + (10 * Math.log(r.rate / g[d].rate)) / Math.log(3)] : []; }));
    const T = at[0], made = `hodgkinHuxley({ T: ${def.T} }).gates`, faster = powr(3, (def.T - T) / 10);
    if (at.length !== 6 || !at.every((t) => Math.abs(t - T) < 0.01) || Math.abs(T - def.T) <= 0.5) return;
    out.push({
      code: 'units.gates', where: `${path}.gates`, T: def.T,
      message: `What this membrane does in time is probably wrong: its gates open and close at Hodgkin and Huxley's rates for ${fmt(T)} K, in a device at ${fmt(def.T)} K, where they are ${fmt(Math.max(faster, 1 / faster))} times ${faster > 1 ? 'faster' : 'slower'}. Likely one was changed without the other.`,
      // (an edit replaces the gates whole: any beside their three are written again)
      fix: `${path}.gates: write the gates of hodgkinHuxley({ T: ${def.T} }), in the same edit as T ('${edited}/gates': ${Object.keys(o.gates).length > 3 ? `{ ...gates, ...${made} }, with gates the ones there now` : made}).`,
      detail: `${path}.gates: the six rates are Hodgkin and Huxley's of ${HH_T} K times ${fmt(powr(3, (T - HH_T) / 10))}, which their Q₁₀ of 3 gives at ${fmt(T)} K. Rates chosen so, by another Q₁₀ or to slow the nerve down, read the same here`,
    });
  };
  // faces: keyed 'A|B' (regions by name), or the positional array
  const regionMaterial = (name) => materials[regions.find((g) => isObj(g) && g.name === name)?.material];
  const faces = Array.isArray(def.interfaces)
    ? def.interfaces.map((f, k) => ({ f, name: `${regions[k]?.name}|${regions[k + 1]?.name}`, path: `interfaces[${k}]`, sides: [regions[k], regions[k + 1]].map((g) => (isObj(g) ? materials[g.material] : undefined)) }))
    : Object.entries(isObj(def.interfaces) ? def.interfaces : {}).map(([name, f]) => ({ f, name, path: `interfaces[${JSON.stringify(name)}]`, sides: name.split('|').map(regionMaterial) }));
  for (const { f, name, path, sides } of faces) {
    if (!isObj(f)) continue;
    gated(path, `interfaces/${name}`, f);
    capacitance(`${path}.capacitance.C`, f.capacitance?.C, membraneLike(f));
    // (an exchange current is an electrode's: a metal on one side, or sides not known)
    if (sides.length !== 2 || sides.some((m) => m === undefined || isObj(m?.conductor))) kinetics(path, f.reactions);
  }
  for (const side of ['left', 'right']) {
    const c = def.contacts?.[side];
    if (!isObj(c)) continue;
    const path = `contacts.${side}`;
    capacitance(`${path}.capacitance.C`, c.capacitance?.C);
    for (const [sname, v] of Object.entries(isObj(c.bath?.c) ? c.bath.c : {})) conc(`${path}.bath.c${key(sname)}`, v);
    if (isNum(c.V) && Math.abs(c.V) > 50) warn('V', `${path}.V`, `A voltage of ${c.V} V is very large`, 'voltages are V');
  }
  for (const [name, p] of Object.entries(isObj(def.ports) ? def.ports : {})) {
    if (!isObj(p)) continue;
    const path = `ports${key(name)}`;
    gated(path, `ports/${name}`, p);
    capacitance(`${path}.capacitance.C`, p.capacitance?.C, membraneLike(p));
    kinetics(path, p.reactions);
    // (an area per volume typed in cm²/cm³ is 100 times too small: a mesh at 10 cm²/cm³ went by)
    if (isNum(p.area) && p.area > 0 && p.area < 100) warn('area', `${path}.area`, `A surface of ${fmt(p.area)} m² in each m³ is under 1 cm² of electrode per cm³`, 'area is m²/m³ (1 cm²/cm³ = 100 m²/m³)');
    for (const [sname, v] of Object.entries(isObj(p.bath?.c) ? p.bath.c : {})) conc(`${path}.bath.c${key(sname)}`, v);
    if (isNum(p.V) && Math.abs(p.V) > 50) warn('V', `${path}.V`, `A voltage of ${p.V} V is very large`, 'voltages are V');
  }
  for (const [name, l] of Object.entries(isObj(def.light) ? def.light : {})) {
    if (isObj(l) && l.flux > 10) warn('flux', `light${key(name)}.flux`, `The light, ${fmt(l.flux)} mol/(m²·s) of photons, is about ${fmt(l.flux / solarPhotonFlux(0))} suns by AM1.5G photon count`, `flux is mol/(m²·s) (photons per cm²·s × 1e4 / ${AVOGADRO.toPrecision(4)})`);
  }
  return out.concat(gradeDiffusivityWarnings(regions)).map((w) => ({ ...w, message: coded(w.message, w.code) }));
}
