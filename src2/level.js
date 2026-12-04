// The kit's half-reaction levels (1.x's src/equation.js level(), taking a result), shared by the kit's
// level() and traces(): levelOf(r, half | electrode, standard, zOf) → per node of r, the electron
// voltage −μ̄_e/F at which the couple is in equilibrium with the local composition (kit.js's contract
// says the rest). zOf(name) gives a participant's charge from the device (the result's, or a
// definition's); without it, or for a name it doesn't know, the charge is read from the result.
import { FARADAY } from './constants.js';
import { stoichiometry, electrodeDisagrees } from './definition.js';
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
// bath's reference ion at V = 0 came out at 1e-49 J/mol, which shows it): refused, since a name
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

export function levelOf(r, reaction, standard, zOf) {
  need(isObj(r) && isObj(r.mu) && isObj(r.V) && isObj(r.Vstd) && r.x?.length > 0, 'level(r, half): r is a result of a 2.0 device (a solve, an advance, …), whose mu, V and Vstd it reads');
  need(isObj(reaction), "level(r, half): give a half-reaction, half('Fe3+ + e- = Fe2+'), or a kit electrode (AgAgCl, SHE)");
  const n = r.x.length, out = new Array(n).fill(NaN);
  // a kit electrode, { ion, offset }: its wire offset below its ion's level (exact: balanced as written)
  if (reaction.ion !== undefined || reaction.offset !== undefined) {
    need(typeof reaction.ion === 'string' && num(reaction.offset), 'level: a kit electrode is { equation, ion, offset } (AgAgCl, SHE)');
    need(r.V[reaction.ion] !== undefined, `level: the electrode exchanges '${reaction.ion}', which isn't a species of this device`);
    // (its equation and fixed, where it carries them, must give its offset: an edit was dropped, review-dec4a F1)
    const why = electrodeDisagrees(reaction, zOf?.(reaction.ion));
    need(why === null, `level: the electrode ${why}, or pass the couple alone, half(equation, fixed)`);
    const V = (standard ? r.Vstd : r.V)[reaction.ion];
    for (let g = 0; g < n; g++) out[g] = V[g] - reaction.offset;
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
  // (unbalanced, its level wouldn't move with φ as a level must)
  need(charge === 0, `level: ${JSON.stringify(equation)} isn't charge-balanced (Σ ν z = ${charge} across it)`);
  for (let g = 0; g < n; g++) {
    // Σ ν μ̄ = 0 at equilibrium, so μ̄_e = −(Σ_others ν μ̄)/ν_e and V_e = −μ̄_e/F
    let s = fixedSum;
    for (const p of parts) s += p.nu * p.mu[g];
    out[g] = s / (nuE * FARADAY);
  }
  return out;
}
