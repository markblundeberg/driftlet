// The kit's half-reaction levels (1.x's src/equation.js level(), taking a result), shared by the kit's
// level() and traces(): levelOf(r, half | electrode, standard, zOf, T) → per node of r, the electron
// voltage −μ̄_e/F at which the couple is in equilibrium with the local composition (level() in kit.js,
// and docs/kit.md, say the rest). zOf(name) gives a participant's charge from the device (the result's, or a
// definition's); without it, or for a name it doesn't know, the charge is read from the result.
import { FARADAY } from './constants.js';
import { stoichiometry, electrodeDisagrees } from './definition.js';
import { fixedAt, referenceAt } from './aqueous-data.js';
import { KitError, need, isObj, num } from './kit-error.js';

// --- half-reactions and their levels (1.x's src/equation.js half() and level(), taking a result)
// (the device's own grammar, definition.js: its refusal a KitError here)
export function equationTerms(fn, equation) {
  need(typeof equation === 'string', `${fn}: give the half-reaction as an equation, e.g. 'Fe3+ + e- = Fe2+'`);
  try {
    return stoichiometry({ equation }, `${fn}: ${JSON.stringify(equation)}`);
  } catch (error) {
    if (error?.name === 'SliceError') throw new KitError(error.message);
    throw error;
  }
}
// A participant's charge where the device's isn't known (a copy of a result), read from the result
// itself (it carries no species list): V = μ̄/(zF) where
// both are finite and V ≠ 0; neutral where its μ̄ is finite and V is not (readout.js gives neutral
// species no V). A species at μ̄ = 0 exactly wherever present shows no charge (in equilibrium a
// bath's reference ion at V = 0 can come out at 1e-49 J/mol, which shows it): refused, since a name
// can't say ('SO42-' is −2, 'H2PO4-' −1).
function chargeOf(r, name) {
  const mu = r.mu[name], V = r.V[name];
  let finite = false, charged = false;
  for (let g = 0; g < mu.length; g++) {
    if (!Number.isFinite(mu[g])) continue;
    finite = true;
    if (Number.isFinite(V?.[g])) {
      charged = true;
      if (V[g] !== 0) return Math.round(mu[g] / (FARADAY * V[g]));
    }
  }
  need(!finite || !charged, `level: '${name}' is at μ̄ = 0 exactly wherever it is, so this result can't show its charge (V = μ̄/(zF) = 0 for any z), and the half-reaction's charge balance can't be checked`);
  return 0;
}

/** A couple as a device at T reads it whose water is the library's: its H2O and AgCl there (fixedAt). A kit electrode is levelOf's own. */
export const coupleAt = (half, T) => (isObj(half?.fixed) && half.offset === undefined ? { ...half, fixed: fixedAt(half.fixed, T, T) } : half);

export function levelOf(r, reaction, standard, zOf, T = undefined) {
  need(isObj(r) && isObj(r.mu) && isObj(r.V) && isObj(r.Vstd) && r.x?.length > 0, 'level(r, half): r is a result of a 2.0 device (a solve, an advance, …), whose mu, V and Vstd it reads');
  need(isObj(reaction), "level(r, half): give a half-reaction, half('Fe3+ + e- = Fe2+'), or a kit electrode (AgAgCl, SHE)");
  const n = r.x.length, out = new Array(n).fill(NaN);
  // a kit electrode, { ion, offset }: its wire offset below its ion's level (exact: balanced as written)
  if (reaction.ion !== undefined || reaction.offset !== undefined) {
    need(typeof reaction.ion === 'string' && num(reaction.offset), 'level: a kit electrode is { equation, ion, offset } (AgAgCl, SHE)');
    need(r.V[reaction.ion] !== undefined, `level: the electrode exchanges '${reaction.ion}', which isn't a species of this device`);
    // (its equation and fixed, where it carries them, must give its offset, or an edit would be dropped)
    const why = electrodeDisagrees(reaction, zOf?.(reaction.ion));
    need(why === null, `level: the electrode ${why}, or pass the couple alone, half(equation, fixed)`);
    const V = (standard ? r.Vstd : r.V)[reaction.ion];
    const offset = referenceAt(reaction, T).offset;
    for (let g = 0; g < n; g++) out[g] = V[g] - offset;
    return out;
  }
  const { equation, fixed = {} } = reaction;
  need(isObj(fixed), 'level: the half-reaction\'s fixed must map participants to their μ (J/mol)');
  const terms = equationTerms('level', equation);
  let nuE = 0, fixedSum = 0, charge = 0;
  const parts = [];
  for (const t of terms) {
    if (t.name === 'e-') {
      nuE += t.nu;
      charge -= t.nu;
    } else if (fixed[t.name] !== undefined) {
      need(num(fixed[t.name]), `level: fixed.${t.name} must be a finite μ (J/mol)`);
      fixedSum += t.nu * fixed[t.name];
    } else {
      need(r.mu[t.name] !== undefined, `level: '${t.name}' is neither a species of this device nor in the half-reaction's fixed`);
      const z = zOf?.(t.name) ?? chargeOf(r, t.name);
      charge += t.nu * z;
      let mu = r.mu[t.name];
      if (standard) {
        // μ° + zFφ: the standard level, zF·Vstd for an ion; a neutral species' μ° alone, from the
        // result's muStd (it has no Vstd: a neutral has no voltage)
        if (z !== 0) mu = r.Vstd[t.name].map((v) => z * FARADAY * v);
        else {
          need(isObj(r.muStd) && r.muStd[t.name] !== undefined, `level: standard: true reads each participant's μ° + zFφ, and '${t.name}' is neutral, its μ° read from the result's muStd, which this copy of a result lacks: pass the result itself, or give its μ° in the half-reaction's fixed`);
          mu = r.muStd[t.name];
        }
      }
      parts.push({ nu: t.nu, mu });
    }
  }
  need(nuE !== 0, `level: ${JSON.stringify(equation)} has no electrons`);
  // (a participant at no node: the level is NaN everywhere, refused by name; asked before the charge
  // balance, which can't read an absent species' charge off the result)
  const nowhere = terms.filter((t) => t.name !== 'e-' && fixed[t.name] === undefined && !r.mu[t.name].some(Number.isFinite));
  if (nowhere.length) throw new KitError(absentEverywhere(r, equation, terms, fixed, nowhere, zOf));
  // (unbalanced, its level wouldn't move with φ as a level must)
  need(charge === 0, `level: ${JSON.stringify(equation)} isn't charge-balanced (Σ ν z = ${charge} across it)`);
  for (let g = 0; g < n; g++) {
    // Σ ν μ̄ = 0 at equilibrium, so μ̄_e = −(Σ_others ν μ̄)/ν_e and V_e = −μ̄_e/F
    let s = fixedSum;
    for (const p of parts) s += p.nu * p.mu[g];
    out[g] = s / (nuE * FARADAY);
  }
  // (each participant somewhere, but never all at one node: NaN everywhere, said)
  need(out.some((v) => !Number.isNaN(v)), `level: no node of this result holds every participant of ${JSON.stringify(equation)} together (${terms.filter((t) => t.name !== 'e-' && fixed[t.name] === undefined).map((t) => `'${t.name}'`).join(', ')}, each somewhere), so its electron level is NaN everywhere`);
  return out;
}

// The refusal of a couple one of whose species is at no node of the result (an insertion host's
// 'Li+ + e- = Li': Li⁰ is the species there, Li⁺ is none). level() is an electron's level, −μ̄_e/F,
// which needs every participant's μ̄ locally, so none is made up. Where one species alone is missing,
// its own level in equilibrium with the rest is what was likely meant (the host's ion level,
// V_Li⁺ = (μ_Li − μ̄_e⁻)/F): written out, with the code that reads it off the result.
function absentEverywhere(r, equation, terms, fixed, nowhere, zOf) {
  const names = nowhere.map((t) => `'${t.name}'`).join(', ');
  const head = `level: ${names} ${nowhere.length > 1 ? 'are' : 'is'} at no node of this result, so the electron level of ${JSON.stringify(equation)} (−μ̄_e/F where the couple is in equilibrium with the local composition) is NaN everywhere`;
  if (nowhere.length > 1) return head;
  // μ̄_X = −(Σ_{j≠X} ν_j μ̄_j + Σ fixed)/ν_X; an ion's voltage V_X = μ̄_X/(z_X F)
  const X = nowhere[0], z = zOf?.(X.name), ion = Number.isInteger(z) && z !== 0, scale = ion ? X.nu * z : X.nu;
  const others = terms.filter((t) => t !== X), fixedSum = others.reduce((q, t) => q + (fixed[t.name] !== undefined ? t.nu * fixed[t.name] : 0), 0);
  const sym = (t) => (t.name === 'e-' || (zOf?.(t.name) ?? 1) !== 0 ? `μ̄_${t.name}` : `μ_${t.name}`);
  const coef = (c) => (Math.abs(c) === 1 ? '' : `${Number(Math.abs(c).toPrecision(6))} `);
  let text = '', code = '';
  // (the positive terms first: (μ_Li − μ̄_e⁻)/F)
  const species = others.filter((t) => fixed[t.name] === undefined).map((t) => ({ t, c: -t.nu / scale })).sort((a, b) => (b.c > 0) - (a.c > 0));
  for (const { t, c } of species) {
    text += `${text ? (c < 0 ? ' − ' : ' + ') : c < 0 ? '−' : ''}${coef(c)}${sym(t)}`;
    code += `${code ? (c < 0 ? ' - ' : ' + ') : c < 0 ? '-' : ''}${Math.abs(c) === 1 ? '' : `${Number(Math.abs(c).toPrecision(6))} * `}r.mu[${JSON.stringify(t.name).replaceAll('"', "'")}][k]`;
  }
  const k0 = -fixedSum / scale;
  if (k0 !== 0) { text += ` ${k0 < 0 ? '−' : '+'} ${Number(Math.abs(k0).toPrecision(6))} J/mol`; code += ` ${k0 < 0 ? '-' : '+'} ${Number(Math.abs(k0).toPrecision(6))}`; }
  const what = ion ? `V_${X.name} = (${text})/F` : `μ̄_${X.name} = ${text}`;
  const read = ion ? `r.x.map((_, k) => (${code}) / FARADAY)` : `r.x.map((_, k) => ${code})`;
  return `${head}. ${ion ? `${X.name}'s own level` : `${X.name}'s own μ̄`} where the rest are, in equilibrium with them (an insertion host's ion level, where the neutral is the species), is ${what}: ${read}`;
}
