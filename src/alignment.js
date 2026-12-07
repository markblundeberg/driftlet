// A pinned plate's neutral alignment, a contact's zeroCharge 'neutral' (definition.js neutralPlan):
// alignNeutral(spec, records) computes, once per compile, the V − φ at the end at which the end box
// holds no charge at equilibrium, and writes it into the plate's hold (and spec's contact), in place
// of the NaN normalize left there. It reads the records' own stores at the end node (the end box's
// Gauss row: each species' amount by its law, the fixed charge) at the common zero-voltage reference:
// - held species at their contact's or port's level, including the offset or neutral μ, with
//   every terminal drive read as zero; rate-linked species at their link's outside level;
// - fixed species at their seeds (c0 there);
// - tied ones at their reaction's zero affinity, Σν_j η_j = fixedA, from the levels before them;
// - each site's members apart by its tree's zero affinities, its total its members' seeds, the root's
//   level the one that puts that total in them (bisection, to the last bit);
// and then φ̂ at the end by bisection on the box's charge, which falls as φ̂ rises (start.js bisect).
// For an admitted Maxwell–Stefan end those levels are independent of the closure's pressure. At
// an open end check the held composition against the volume closure at that root. A reaction the plan
// reads whose participants are all known (a site's cycle, a species tied twice) must stand at zero
// affinity there, or the levels the contact holds admit no equilibrium at this end: refused by name.
// The reference is a convention, the end's own: every terminal at zero drive, and each level the end's
// contact or a port over the end node holds or rate-links at that holder's offset. Only reservoirs at the
// end are made to agree. One elsewhere that holds a species at another offset (the far contact holding X at
// 0 where a port rate-links it at 36 mV over the end) leaves the device at zero drive out of equilibrium:
// X flows between them, and the end box at that state is not neutral (9 A/m² and 0.30 C/m² on the plate in
// 2.0/review-dec3b's case D2, its F5), neither refused nor warned. The plate is neutral at the reference,
// not at the device's own zero-drive state, which a contact's own rate link left the same way before.
import { key } from './features.js';
import { bisect } from './start.js';
import { SliceError } from './definition.js';

export function alignNeutral(spec, records) {
  for (const side of ['left', 'right']) {
    const phi = spec.contacts[side].phi;
    if (phi.type !== 'pinned' || !phi.plan) continue;
    phi.zeroCharge = neutralZeroCharge(spec, side, phi.plan, records);
    // (the plate's hold, built with the NaN: φ̂ = V̂ − zeroCharge/V_T, as features.js contact writes it)
    const hold = records.flatMap((r) => r.holds).find((h) => h.key === key.phi(phi.plan.g) && h.terminal === side);
    hold.level = { ...hold.level, constant: -phi.zeroCharge / spec.VT };
  }
}

function neutralZeroCharge(spec, side, plan, records) {
  const { species, reactions, VT } = spec, { g } = plan, path = `contacts.${side}.zeroCharge: 'neutral'`;
  const refuse = (why) => { throw new SliceError(`${path} aligns the plate where the end is neutral at equilibrium, but ${why}. Give zeroCharge a number (V − φ at the end where the plate holds no charge, V)`); };
  const stores = records.flatMap((r) => r.stores), holds = records.flatMap((r) => r.holds);
  const values = new Map(), X = new Float64Array(64), slope = new Float64Array(64);
  const eta = (i) => key.eta(g, i);
  // (an input at the common zero-drive reference: every terminal's drive term is zero)
  const read = (x) => {
    let v = x.constant;
    for (const [k, w] of x.terms) {
      const u = values.get(k);
      if (u === undefined) refuse(`the end's stores read ${k.startsWith('eta@') ? `'${species[Number(k.split(':')[1])]?.name}''s level` : k} there, which nothing at this end fixes`);
      v += w * u;
    }
    return v;
  };
  const amount = (st) => {
    const n = st.inputs.length;
    for (let k = 0; k < n; k++) X[k] = read(st.inputs[k]);
    return st.law.value(st.params, X.subarray(0, n), slope);
  };
  const storeOf = (i) => stores.find((st) => st.id === key.amount(g, i));
  for (const i of plan.held) {
    const k = spec.contacts[side].links[i].type === 'equilibrium' ? eta(i) : key.outside(side, i);
    values.set(eta(i), read(holds.find((h) => h.key === k).level));
  }
  for (const { i, name, linked } of plan.portLevels) {
    const k = linked ? key.portOutside(name, i) : eta(i);
    const level = read(holds.find((h) => h.key === k).level), prior = values.get(eta(i));
    if (prior !== undefined && Math.abs(prior - level) > 1e-9 * Math.max(1, Math.abs(prior), Math.abs(level))) {
      refuse(`the port '${name}' and another reservoir give '${species[i].name}' different levels at the common zero-drive reference`);
    }
    values.set(eta(i), level);
  }
  // Σ_{j ≠ skip} ν_j η_j over a reaction's participants
  const sum = (rx, skip) => rx.nu.reduce((t, { i, nu }) => (skip.includes(i) ? t : t + nu * values.get(eta(i))), 0);
  for (const { i, r } of plan.tied) {
    const rx = reactions[r], nu = rx.nu.find((t) => t.i === i).nu;
    values.set(eta(i), (rx.fixedA - sum(rx, [i])) / nu);
  }
  // each site: its members' levels less its root's (ψ-free: zero affinity reads differences alone)
  const sites = plan.sites.map(({ root, members, tree }) => {
    const d = new Map([[root, 0]]);
    for (const { from, to, r } of tree) {
      const rx = reactions[r], nu = rx.nu.find((t) => t.i === to).nu;
      // ν_from η_from + ν_to η_to + Σ_rest = fixedA, ν_from = −ν_to: η_to = η_from + (fixedA − Σ_rest)/ν_to
      d.set(to, d.get(from) + (rx.fixedA - sum(rx, [from, to])) / nu);
    }
    const own = members.map((i) => ({ i, st: storeOf(i), d: d.get(i) }));
    return { root, own, total: own.reduce((t, m) => t + m.st.seed, 0) };
  });
  const box = stores.filter((st) => st.gauss === key.phi(g));
  const fixed = new Set(plan.fixed);
  const charge = (psi) => {
    values.set(key.phi(g), psi);
    for (const { own, total } of sites) {
      const put = (y) => { for (const m of own) values.set(eta(m.i), y + m.d); };
      const y = bisect((y) => { put(y); return total - own.reduce((t, m) => t + amount(m.st), 0); }, 0);
      if (!Number.isFinite(y)) refuse(`no level of '${species[own[0].i].name}' puts its site's total (its c0 there) in its states`);
      put(y);
    }
    let q = 0;
    for (const st of box) {
      if (st.of === 'charge') { q += amount(st); continue; }
      const i = Number(st.row.split(':')[1]);
      if (species[i].z !== 0) q += species[i].z * (fixed.has(i) ? st.seed : amount(st));
    }
    return q;
  };
  const psi = bisect(charge, 0);
  if (!Number.isFinite(psi)) refuse('its charge there keeps one sign at every alignment');
  charge(psi);
  const reg = side === 'left' ? spec.regions[0] : spec.regions.at(-1);
  if (reg.mixtureEnds?.[side] === 'open') {
    const { list, w } = spec.materials[reg.material].ms;
    let volume = 0, gross = 0;
    for (const [k, i] of list.entries()) {
      if (w[k] === 0) continue;
      const st = storeOf(i), part = w[k] * (amount(st) / st.measure);
      volume += part;
      gross += Math.abs(part);
    }
    if (!Number.isFinite(volume) || Math.abs(volume - 1) > 1e-9 * Math.max(1, gross)) {
      refuse(`'${reg.name}'s reservoir levels at neutrality give Σ v̄ᵢcᵢ = ${volume.toPrecision(6)}; its Maxwell–Stefan closure requires Σ v̄ᵢcᵢ = 1. Give reservoir levels that keep the closure`);
    }
  }
  // the reactions the plan reads, where it reads a level they fix: at zero affinity there
  const set = new Set([...plan.tied.map((t) => t.i), ...plan.sites.flatMap((s) => s.members)]);
  for (const r of plan.reactions) {
    const rx = reactions[r];
    if (!rx.nu.some((t) => set.has(t.i)) || rx.nu.some((t) => !values.has(eta(t.i)))) continue;
    const affinity = rx.fixedA - sum(rx, []), scale = rx.nu.reduce((t, { i, nu }) => t + Math.abs(nu * values.get(eta(i))), Math.abs(rx.fixedA));
    if (!(Math.abs(affinity) <= 1e-9 * Math.max(1, scale))) {
      refuse(`the levels this contact holds aren't in equilibrium with each other through ${rx.path}${rx.equation ? ` (${rx.equation})` : ''}, whose affinity at the end would be ${affinity.toPrecision(3)} RT: there is no equilibrium at this end to align to`);
    }
  }
  return -psi * VT;
}
