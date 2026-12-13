// The cold start: a first state built from the facts alone, good enough for Newton on the slice's
// devices. coldStart(model, Vhat, drive) → { u, uLo } or throws a StartError naming what's missing.
// Its tiers, each reading roles only:
//   1. held levels (their holds' drive values), spread along each stretch a held box feeds by
//      linear interpolation in x between the held nodes (constant beyond them);
//   2. φ̂: held φ̂ (pinned) are the drive's already; elsewhere local neutrality of the node's
//      charge box over the stores whose levels are known (closed ones at their seeds), solved by
//      bisection, but only in a box holding charge of both signs (on one sign there is no neutral
//      point: the search would find where the amount underflows, φ̂ ≈ 718); else, where the box
//      holds mobile charge of both signs, the mean of the device's φ̂
//      anchors (a screened bulk), and elsewhere linear interpolation between the anchors
//      (Laplace's line, whose concentrations stay those of its ends): held φ̂ and each terminal
//      plate's point of zero charge;
//   2c. with { mixed: true } (steady's retry where Newton from this start stalls), a stretch held at
//      two or more places at different concentrations, which no reaction touches and whose boxes hold no
//      fixed charge unless strictly neutral (a junction's ions between two baths, or through a charged
//      frit), at concentrations mixed linearly in x between its holds' (Henderson's profile), at tier
//      2's φ̂; then φ̂ again by neutrality in every box it moved, both sides of a Donnan face (in a
//      charged neutral box, the Donnan equilibrium with the mix: Teorell–Meyer–Sievers' local picture);
//   3. levels a reaction fixes: a species channel with one participant left unknown takes it at
//      zero affinity (its compiled affinity, a held participant at its hold's level), or, with
//      reactionSeeds (steady's retry), a neutral store the definition seeds (c0) at its seed's level;
//   3a. with { neutral: true } (steady's retry where Newton from this start fails), φ̂ again in each
//      box where tier 3 set a charged level (tier 2 counted it unknown): local neutrality over the
//      box's bulk stores (a diffuse layer's excess left out), and each face plane beside it started
//      at the box's φ̂, its diffuse layer uncharged (recharged: how many boxes, on every start);
//   3a′. with { across: true } (the retry where Newton from this start stalls), a box still blind (tier 2 placed it knowing no level there) that a sealed ion reaches from placed ones: the φ̂ that gives the ion,
//      at its seeds, one level through both (a galvanic cell's far side, past its separator), its planes with it;
//   3b. a lattice's sites (a port's surface): its species' levels from their seeds together, where
//      no level knows them yet;
//   4. closed stretches: first a site's two states (two closed one-store stretches that every
//      species channel touching either joins only to the other, a trap's empty and filled
//      states), their seeds' total shared where those channels' net rate vanishes at the levels
//      above (sites()); then each other one flat level that puts the seeds' total in the stretch
//      (the level its amount fixes; a floating conductor's face charges seed 0, an uncharged
//      electrode), or, missing a seed, a refusal naming the store;
//   5. states (a gate's fraction): its modulating channel's zero at the levels above, within its
//      bounds (a gate at α/(α + β) of the starting membrane voltage);
//   6. a Maxwell–Stefan mixture's closures (layout's closures): at each closed box, its free species'
//      amount (the unheld one taking the most room, features.js) the one its closure's row leaves at
//      the other stores' amounts above, its level by its law's inverse (a sealed stretch's flat
//      levels from seeds that keep the closure keep it already, to rounding);
//   7. with { planes: true } (steady's retry where a cold solve's answer is frozen), last, each face
//      plane where its own Gauss row balances at the potentials beside it, the double layer at its
//      local equilibrium (balancePlanes).
// With { seeds: true } (a start advance projects onto its seeds), tier 2's neutrality counts each
// seeded charged store whose level tier 1 knows at its seed, where its box keeps another store whose
// amount follows φ̂ and no diffuse layer's excess (the start neutral around the seeds the projection keeps), and after tier 2 each
// seeded neutral store's level is the one its seed fixes, by its law's inverse, in place of tier 1's.
// With { across } as well, a box it placed blind takes the φ̂ of the start without seeds.
// With { voltages } (steady's retry: a terminal's V where it is an unknown, thermal units, by terminal;
// undefined where not given) a current- or resistance-driven terminal starts at the V given, so the
// levels tier 3 chains from its electrode start from it. A current-driven terminal with no V given
// takes the one floatingVoltages (below) finds, where it finds one, unless { floating: false }; so
// does one behind a resistance, where another terminal holds a voltage (its open circuit's).
// Flux and displacement slots start at zero; a held level is no slot (its value is the drive's). The policy (the tiers' order, interpolation, the
// screened-bulk guess) is the start's own; every number it reads is a record's.
import { affine, evaluate, workspace } from './assemble.js';
import { powi } from './pow.js';
import { forcedCurrent } from './facts.js';

export class StartError extends Error {
  constructor(message, fault) {
    super(message);
    this.name = 'StartError';
    this.fault = { kind: 'start', ...fault }; // (refusals.js: its facts, for a page's words)
  }
}

// The value of the one slot an affine row pins, solving w·u_s + constant + drive = 0.
function pinned(x, Vhat, acc) {
  const s = x.form.slots[0], w = x.form.weights[0];
  const rest = affine({ ...x, form: { slots: new Int32Array(0), weights: new Float64Array(0) } }, null, null, Vhat, acc);
  return { slot: s, value: -rest / w };
}

// Interpolate (x_k, v_k) at x: linear inside, constant beyond.
function interpolate(points, x) {
  if (points.length === 1 || x <= points[0][0]) return points[0][1];
  for (let k = 1; k < points.length; k++) {
    if (x <= points[k][0]) {
      const [x0, v0] = points[k - 1], [x1, v1] = points[k];
      return x1 === x0 ? v1 : v0 + ((v1 - v0) * (x - x0)) / (x1 - x0);
    }
  }
  return points[points.length - 1][1];
}

// A root of a decreasing function f on the line by bracketing and bisection, or NaN (alignment.js's too). (Where f has no
// value, NaN, an end steps back toward the guess: a statistics model past its fold, Debye–Hückel's
// at a φ̂ that would crowd one ion, is beyond the root, not short of it.) hint: a point to try first
// where the guess has no value (a neighbouring box's root).
export function bisect(f, guess, hint = NaN) {
  // (the guess itself without a value: the nearest point that has one, outward both ways; then the hint;
  // then, where the doubling steps jumped over it, a scan at half a unit out to ±800, beyond which e^709
  // holds no density. Debye–Hückel's window in φ̂ where neither ion of 10 mM HCl is past its fold is ~11 RT
  // wide, which doubling steps from 0 jump over.)
  if (Number.isNaN(f(guess))) {
    let found = false;
    for (let k = 0; k < 60 && !found; k++) {
      for (const sgn of [1, -1]) { const x = guess + sgn * powi(2, k - 3); if (!Number.isNaN(f(x))) { guess = x; found = true; break; } }
    }
    if (!found && Number.isFinite(hint) && !Number.isNaN(f(hint))) { guess = hint; found = true; }
    for (let j = 1; j <= 1600 && !found; j++) {
      for (const sgn of [1, -1]) { const x = guess + sgn * 0.5 * j; if (!Number.isNaN(f(x))) { guess = x; found = true; break; } }
    }
  }
  // (each end out until f has its sign there. One with no value there comes back halfway to the last point that has one short of the root, and from there goes out only
  // halfway to where none was: the root may sit a hair inside that edge, a 2:1 salt's at 50 mM 0.07 RT from it)
  let lo = guess - 1, hi = guess + 1, flo = f(lo), fhi = f(hi), short = [guess, guess], none = [NaN, NaN];
  for (let k = 0; k < 60 && !(flo >= 0 && fhi <= 0); k++) {
    const w = (hi - lo) * 2;
    if (Number.isNaN(flo)) { none[0] = lo; lo = 0.5 * (lo + short[0]); flo = f(lo); } else if (!(flo >= 0)) { short[0] = lo; lo = Number.isNaN(none[0]) ? lo - w : 0.5 * (lo + none[0]); flo = f(lo); }
    if (Number.isNaN(fhi)) { none[1] = hi; hi = 0.5 * (hi + short[1]); fhi = f(hi); } else if (!(fhi <= 0)) { short[1] = hi; hi = Number.isNaN(none[1]) ? hi + w : 0.5 * (hi + none[1]); fhi = f(hi); }
  }
  if (!(flo >= 0 && fhi <= 0)) return NaN;
  for (let k = 0; k < 200; k++) {
    const mid = 0.5 * (lo + hi);
    if (!(mid > lo && mid < hi)) break; // to the last bit
    if (f(mid) > 0) lo = mid; else hi = mid;
  }
  return 0.5 * (lo + hi);
}

// Tier 4's first case, a site's two states: two closed stretches of one store each (with its inverse, seeded
// above 0) that every species channel touching either joins only to the other, at ν opposite and equal (their
// sum conserved), at rates whose other participants are known: a trap's empty and filled states. Their seeds'
// total is shared where those channels' net rate into the second vanishes at the known levels (zero affinity
// where one channel joins them; SRH's occupancy where each carrier's capture does), a root in the log-odds of
// the split by bisection, not seed by seed: at a pn junction's face the n side's seeds are its bulk's
// occupancy at a φ̂ (the shared tie's) 18.5 RT from its bulk's, the capture 18.5 RT from zero affinity, and
// Newton's first correction would move an empty trap's level by millions of RT. Each stretch keeps its seed
// in seeded.
function sites(model, u, uLo, Vhat, known, seeded, X, slope) {
  const L = model.layout, D = model.facts, n = L.n, acc = new Float64Array(2);
  const id = D.stretches.id, open = (r) => r < n && !known[r];
  const own = new Map();
  for (const st of L.stores) if (st.row >= 0 && open(st.row) && !st.isotherm) own.set(id[st.row], [...(own.get(id[st.row]) ?? []), st]);
  const touching = new Map();
  for (const c of L.channels) {
    if (c.carries !== 'species') continue;
    for (const r of c.rows) if (open(r)) touching.set(id[r], new Set([...(touching.get(id[r]) ?? []), c]));
  }
  // the channels' ν on stretch s, if each touches exactly {s, t} among the open ones at ν opposite
  // and equal, with a rate; else null
  const nuOn = (s, t) => {
    const out = [];
    for (const c of touching.get(s) ?? []) {
      if (!c.law || c.join === 'equilibrium') return null;
      let ns = 0, nt = 0;
      for (let j = 0; j < c.rows.length; j++) {
        const r = c.rows[j];
        if (!open(r)) continue;
        if (id[r] === s) ns += c.nu[j]; else if (id[r] === t) nt += c.nu[j]; else return null;
      }
      if (ns === 0 || ns !== -nt) return null;
      out.push([c, nt]);
    }
    return out;
  };
  const level = (st, amount, members) => {
    for (const r of members) u[r] = 0;
    return st.law.inverse(st.params, amount) - affine(st.inputs[0], u, uLo, Vhat, acc);
  };
  for (const [s, ss] of own) {
    if (ss.length !== 1 || !(ss[0].seed > 0) || !ss[0].law.inverse || ss[0].inputs.length !== 1) continue;
    const partners = new Set();
    for (const c of touching.get(s) ?? []) for (const r of c.rows) if (open(r) && id[r] !== s) partners.add(id[r]);
    if (partners.size !== 1) continue;
    const [t] = partners, ts = own.get(t);
    if (!ts || ts.length !== 1 || !(ts[0].seed > 0) || !ts[0].law.inverse || ts[0].inputs.length !== 1) continue;
    // (each way: every channel touching either joins it to the other; into: their ν on b)
    const into = nuOn(s, t);
    if (!into || !into.length || !nuOn(t, s)) continue;
    const a = ss[0], b = ts[0], A = D.stretches.lists[s], B = D.stretches.lists[t], total = a.seed + b.seed;
    // y: the log-odds of a's share; the net rate into b rises with it
    const put = (y) => {
      const la = level(a, total / (1 + Math.exp(-y)), A), lb = level(b, total / (1 + Math.exp(y)), B);
      for (const r of A) u[r] = la;
      for (const r of B) u[r] = lb;
    };
    const net = (y) => {
      put(y);
      let p = 0;
      for (const [c, nu] of into) {
        for (let k = 0; k < c.inputs.length; k++) X[k] = affine(c.inputs[k], u, uLo, Vhat, acc);
        p += nu * c.law.value(c.params, X.subarray(0, c.inputs.length), slope);
      }
      return -p;
    };
    const y = bisect(net, Math.log(a.seed / b.seed));
    if (!Number.isFinite(y)) continue;
    put(y);
    for (const r of [...A, ...B]) known[r] = 1;
    seeded[s] = a.seed;
    seeded[t] = b.seed;
  }
}

// A floating terminal's voltage (one held at a current, its V an unknown) where the cold start can say it,
// from a first pass of the start with the terminal's own levels withheld: its holds' stretches (fed by its
// holds alone: a contact metal, a contact's ion) left out of tier 1, and no channel chaining from its voltage
// or holds. Through tier 4 that pass places what the held levels reach through reactions at zero affinity
// (tier 3), and what's sealed from its inventory, the seeds' total, which is what a held current conserves
// (tier 4: a withheld stretch the chain didn't reach is one). Each withheld stretch's level at its hold's
// node, read back through the hold, is a voltage; where there's none, each reaction joining the terminal's
// held level to levels the pass knows gives the voltage at its zero affinity (a port's electrode, which has
// no stretch). Where they agree (to 1e-6 RT) it's the terminal's start, by terminal (undefined where not).
// Started at the held terminal's voltage instead, a stack of n Li cells at I = 0 would put the far contact's
// face 130·n RT from its couple's equilibrium (its Butler–Volmer rate e^{65n} of its exchange current). A
// start from an inventory can be a worse one than the held terminal's (a few cells stall from a few RT off
// and converge from tens), so steady retries without it (coldStart's floating: false). Behind a resistance
// the same: its open circuit's voltage, where it finds one, in place of its source's (started at its source,
// that stack's far face would sit n·130 RT from its couple, at every R). The open circuit is the large-R end
// (every face at zero affinity); toward small R the answer goes to the source, which is steady's retry. Read
// from a reaction's chain or a reaction at the terminal first, a sealed inventory's level (tier 4) last: it
// holds an amount which only a held current conserves.
function floatingVoltages(model, Vhat, options) {
  const L = model.layout, D = model.facts, kinds = model.drive().terminalKinds, given = options.voltages;
  const floating = new Set();
  // (behind a resistance too, where a terminal holds a voltage to read the others from: the gauge)
  const gauged = kinds.includes('V');
  // (a steady state's start, not behind R where no steady current can pass it: its V is then its source's,
  // where the start without it puts it, and its open circuit is the far end of the load line, volts away for
  // a K⁺ contact on a region where K⁺ is blocked. Advance's start at t = 0 (seeds) floats it still: there its
  // open circuit is its uncharged plate, the cold start's convention, where at its source a gate behind R
  // would begin charged to C·V_s, a charge that can't have passed R by then)
  const passing = kinds.map((k) => (k === 'I' ? 'I' : 'V'));
  const atSource = (t) => !options.seeds && forcedCurrent(L, D, passing, t);
  L.terminalSlot.forEach((s, t) => { if (s >= 0 && (kinds[t] === 'I' || (gauged && kinds[t] === 'R' && !atSource(t))) && !Number.isFinite(given?.[t])) floating.add(t); });
  if (!floating.size || kinds.every((k) => k === 'I')) return null;
  // (a stretch fed by holds of one floating terminal alone)
  const by = new Map();
  for (const { hold, stretches } of D.fed) for (const s of stretches) { if (!by.has(s)) by.set(s, new Set()); by.get(s).add(hold.terminal); }
  // (a terminal that finds no voltage keeps its start without, the held one's or its source's, and the pass
  // runs again with its holds feeding tier 1 from there, so the others' voltages read the levels its holds
  // give, rather than levels its withheld stretches left out)
  for (let pass = 0; pass <= kinds.length; pass++) {
    const read = voltagesFrom(model, Vhat, options, floating, by);
    if (!read) return null;
    const { out, none } = read;
    if (!none.size) return out;
    if (none.size === floating.size) return null;
    for (const t of none) floating.delete(t);
  }
  return null;
}

// floatingVoltages' pass, for the terminals floating: { out (by terminal, undefined where not), none
// (those that found none, or none that moves them) }, or null where the pass can't be made.
function voltagesFrom(model, Vhat, options, floating, by) {
  const L = model.layout, D = model.facts, kinds = model.drive().terminalKinds, given = options.voltages;
  const withheld = new Set();
  for (const [s, ts] of by) if (ts.size === 1 && floating.has([...ts][0])) withheld.add(s);
  let pre;
  try {
    pre = coldStartOnce(model, Vhat, { ...options, chain: { withheld, slots: new Set([...floating].map((t) => L.terminalSlot[t])), terminals: floating } });
  } catch (error) {
    if (error.name !== 'StartError') throw error;
    return null; // (the start proper says why)
  }
  const { u, uLo, known, reacted } = pre;
  const acc = new Float64Array(2), x = model.x, out = given ? Array.from(given) : [], channels = L.channels, none = new Set();
  for (const t of floating) {
    const slot = L.terminalSlot[t], found = [], held2 = [];
    for (const { hold, stretches, nodes } of D.fed) {
      if (hold.terminal !== t) continue;
      const j = Array.from(hold.level.form.slots).indexOf(slot);
      if (j < 0) continue;
      stretches.forEach((s, k) => {
        if (!withheld.has(s)) return;
        // (its member nearest the hold's node: tier 1 spreads a held level constant beyond its nodes)
        let r;
        for (const q of D.stretches.lists[s]) if (r === undefined || Math.abs(x[L.node[q]] - x[nodes[k]]) < Math.abs(x[L.node[r]] - x[nodes[k]])) r = q;
        if (r === undefined || !known[r]) return;
        const keep = u[slot], keepLo = uLo[slot];
        u[slot] = 0; uLo[slot] = 0;
        const rest = affine(hold.level, u, uLo, Vhat, acc);
        u[slot] = keep; uLo[slot] = keepLo;
        // (behind a resistance, a level a reaction chained to it first, and one an inventory holds (tier 4)
        // only where no reaction says more, below: that level holds an amount which only a held current
        // conserves. A metal's sealed electrons would put it at its source where its face's couple, at zero
        // affinity, says its open circuit; a K⁺ contact whose sealed K⁺ alone says its open circuit is read
        // from that)
        (kinds[t] === 'R' && !reacted.has(r) ? held2 : found).push((u[r] + uLo[r] - rest) / hold.level.form.weights[j]);
      });
    }
    // (no stretch of its own that the chain reached, a port's electrode: the voltage at which each reaction
    // joining its held level to levels the start knows (a sealed ion's, from its inventory, tier 4) is at
    // zero affinity; chained from the other terminal's voltage instead, M⁺ + e⁻ = M(s) at a port held at I =
    // 0 starts M⁺ tens of RT from the level its inventory holds, and the first linear solve loses every
    // digit)
    // (transport into the terminal's held box first, the channels joining it to another node: a reaction
    // inside the box reads levels the start took from c0, which needn't be at equilibrium with the rest, and
    // where the two disagree nothing floats)
    const viaTransport = [];
    if (!found.length) {
      for (const c of channels) {
        if (c.carries !== 'species' || !c.law || !(c.readback.some(({ h }) => L.readbacks[h].terminal === t) || Array.from(c.A.form.slots).includes(slot))) continue;
        if (!Array.from(c.rows).every((r) => known[r])) continue;
        const keep = u[slot], keepLo = uLo[slot];
        uLo[slot] = 0;
        u[slot] = 0;
        const a0 = affine(c.A, u, uLo, Vhat, acc);
        u[slot] = 1;
        const a1 = affine(c.A, u, uLo, Vhat, acc);
        u[slot] = keep; uLo[slot] = keepLo;
        if (a1 !== a0) {
          const own = c.readback.filter(({ h }) => L.readbacks[h].terminal === t).map(({ h }) => L.readbacks[h].node);
          (own.length && Array.from(c.rows).some((r) => !own.includes(L.node[r])) ? viaTransport : found).push(-a0 / (a1 - a0));
        }
      }
      if (viaTransport.length) { found.length = 0; for (const v of viaTransport) found.push(v); }
    }
    if (!found.length) for (const v of held2) found.push(v);
    // (and only where it moves the terminal from its start without, the held one's voltage (its source's
    // behind R): else the start is the same, and steady's retry without it would run Newton from it twice, as
    // for a diode held at a current, whose contacts' levels both feed its carriers)
    const held = kinds[t] === 'R' ? Vhat[t] : Vhat[kinds.findIndex((k) => k !== 'I')];
    if (found.length && found.every((v) => Number.isFinite(v) && Math.abs(v - found[0]) <= 1e-6) && Math.abs(found[0] - held) > 1e-6) out[t] = found[0];
    else none.add(t);
  }
  return { out, none };
}

// { floating: false } leaves a floating terminal at the held terminal's voltage, or its source's behind R (steady's retry where
// Newton from floatingVoltages' start fails); a start that took any is marked floated.
// { planes: true } puts each face plane where its own row balances, last (balancePlanes: steady's retry
// where a cold solve's answer is frozen).
export function coldStart(model, Vhat, { floating = true, planes = false, ...options } = {}) {
  const voltages = floating ? floatingVoltages(model, Vhat, options) : null;
  const start = voltages ? { ...coldStartOnce(model, Vhat, { ...options, voltages }), floated: true } : coldStartOnce(model, Vhat, options);
  if (planes) balancePlanes(model, Vhat, start.u, start.uLo);
  return start;
}

// With { planes }, last, each face plane (a diffuse layer's, an adsorbate's inner plane) where its own Gauss
// row balances at the potentials the tiers put beside it: the double layer at its local equilibrium, the drop
// between a metal and the electrolyte shared by the Stern capacitance and the diffuse layer as they hold it.
// Tiers 2b and 3a start a plane at its bulk's φ̂ (ψ = 0, the layer uncharged), which beside a metal at a
// voltage leaves the whole drop on the Stern capacitor with nothing to balance its charge: a floating Pt in
// Fe³⁺/Fe²⁺ with Cl⁻ adsorbing, started at its rest, has its plane row 1e11 times its tolerance, and Newton's
// damped steps carry the floating V to a full chloride layer that throttles the couple, volts off, called
// steady; from the balanced plane it stays at the rest. A retry, not the start: as the start it stalls cold
// solves that converge without it (a Marcus face held at a voltage: the whole drop put on the diffuse layer,
// its edge's ions e^ψ off). A Gauss row is monotone in its own φ̂, so each plane's root is bracketed (steps
// of 1, 2, 4 … 256 RT either side) and found by regula falsi (Illinois); one unbracketed, or one whose row
// already balances, keeps its start. Covariant: the row reads differences of φ̂ (as tier 2b's). Two planes at
// a face (inner and outer) are swept twice.
function balancePlanes(model, Vhat, u, uLo) {
  const L = model.layout, planes = [];
  for (let s = 0; s < L.n; s++) if (L.kind[s] === 'phi' && /^(plane|inner)@/.test(L.keys[s])) planes.push(s);
  if (!planes.length) return;
  const ws = workspace(model);
  const row = (s, x) => { u[s] = x; uLo[s] = 0; evaluate(model, u, uLo, Vhat, ws); return ws.F[s]; };
  for (let sweep = 0; sweep < (planes.length > 1 ? 2 : 1); sweep++) {
    for (const s of planes) {
      const x0 = u[s] + uLo[s], f0 = row(s, x0);
      if (!Number.isFinite(f0) || !(Math.abs(f0) > 1e-12 * ws.scale[s])) continue;
      let a = x0, fa = f0, b = NaN, fb = NaN;
      for (let step = 1; step <= 256 && !Number.isFinite(b); step *= 2) {
        for (const x of [x0 + step, x0 - step]) {
          const f = row(s, x);
          if (Number.isFinite(f) && (f === 0 || Math.sign(f) !== Math.sign(f0))) { b = x; fb = f; break; }
        }
      }
      if (!Number.isFinite(b)) { row(s, x0); continue; }
      // (regula falsi, Illinois's: the retained end's value halved when it is kept twice; and a
      // bisection wherever the bracket hasn't halved in two steps, since an exponential's side at one
      // end, e^200 against 1e5, moves a false position by nothing)
      let lo = Math.min(a, b), hi = Math.max(a, b), flo = a < b ? fa : fb, fhi = a < b ? fb : fa, side = 0;
      const widths = [hi - lo, hi - lo];
      for (let it = 0; it < 200 && flo !== 0 && fhi !== 0 && hi - lo > 1e-12 * (1 + Math.abs(hi)); it++) {
        const falsi = hi - (fhi * (hi - lo)) / (fhi - flo);
        const c = hi - lo > 0.5 * widths[it % 2] || !(falsi > lo && falsi < hi) ? 0.5 * (lo + hi) : falsi;
        widths[it % 2] = hi - lo;
        const fc = row(s, c);
        if (!Number.isFinite(fc)) break;
        if (Math.sign(fc) === Math.sign(flo)) { lo = c; flo = fc; if (side === -1) fhi /= 2; side = -1; } else { hi = c; fhi = fc; if (side === 1) flo /= 2; side = 1; }
        if (Math.abs(fc) <= 1e-13 * ws.scale[s]) break;
      }
      // (the end nearer its root: its row's own value, the halved ones being the method's)
      const xl = lo, xh = hi, rl = Math.abs(row(s, xl)), rh = Math.abs(row(s, xh)), best = rl <= rh ? xl : xh;
      row(s, Math.min(rl, rh) <= Math.abs(f0) ? best : x0);
    }
  }
}

function coldStartOnce(model, Vhat, { seeds = false, reactionSeeds = false, mixed = false, neutral = false, across = false, voltages = null, chain = null } = {}) {
  const L = model.layout, D = model.facts, x = model.x;
  const { n, stores, holds, channels, chargeBox } = L;
  const u = new Float64Array(n), uLo = new Float64Array(n), known = new Uint8Array(n);
  const acc = new Float64Array(2), slope = new Float64Array(L.arity), X = new Float64Array(L.arity);
  const at = (s) => x[L.node[s]];
  // a terminal's voltage where it's an unknown: behind a resistance its source's, at a held
  // current the voltage a held terminal has (an open circuit's, in a device that makes none)
  {
    const kinds = model.drive().terminalKinds, held = kinds.findIndex((k) => k !== 'I');
    L.terminalSlot.forEach((s, t) => { if (s >= 0) { u[s] = Number.isFinite(voltages?.[t]) ? voltages[t] : kinds[t] === 'R' ? Vhat[t] : Vhat[held]; known[s] = 1; } });
  }
  const isKnown = (r) => r >= n || known[r] === 1; // a held box's level is its hold's
  const storeAmount = (st) => {
    for (let k = 0; k < st.inputs.length; k++) X[k] = affine(st.inputs[k], u, uLo, Vhat, acc);
    return st.law.value(st.params, X.subarray(0, st.inputs.length), slope);
  };

  // 0. a liquid's closure's pressure where its levels are all held (a reservoir: its λ̃ by its closure, tier
  // 7's bisection), spread along its region by linear interpolation in x (constant beyond), so that every
  // tier below reads a level as the full potential it is (at λ̃ = 0 a reservoir's held levels, μ − RT v̄ c_T,
  // read as stored ones would put a solute's interior far under its c)
  const relations = (L.closures ?? []).filter((cl) => cl.free < 0);
  const reservoirLambda = (cl) => {
    const f = (lam) => { u[cl.slot] = lam; uLo[cl.slot] = 0; let a = cl.constant; for (const { store, w } of cl.stores) a += w * storeAmount(store); return a; };
    let lo = -1, hi = 1;
    for (let k = 0; k < 80 && f(lo) < 0; k++) lo *= 2;
    for (let k = 0; k < 80 && f(hi) > 0; k++) hi *= 2;
    for (let k = 0; k < 200; k++) { const mid = 0.5 * (lo + hi); if (f(mid) > 0) lo = mid; else hi = mid; }
    f(0.5 * (lo + hi));
  };
  {
    const atReservoir = relations.filter((cl) => !cl.terms.length);
    for (const cl of atReservoir) reservoirLambda(cl);
    const { grid } = model.spec, byRegion = new Map();
    for (const cl of atReservoir) { const g = L.node[cl.slot], r = grid.nodeRegion[g]; if (!byRegion.has(r)) byRegion.set(r, []); byRegion.get(r).push([grid.x[g], u[cl.slot]]); }
    for (let s = 0; s < n; s++) {
      if (L.kind[s] !== 'pressure' || L.block[s] < 0) continue;
      const pts = byRegion.get(grid.nodeRegion[L.node[s]]);
      if (!pts || atReservoir.some((cl) => cl.slot === s)) continue;
      const x = grid.x[L.node[s]];
      if (pts.length === 1) u[s] = pts[0][1];
      else { const [[x0, l0], [x1, l1]] = pts[0][0] <= pts[1][0] ? pts : [pts[1], pts[0]]; const t = Math.min(1, Math.max(0, (x - x0) / (x1 - x0))); u[s] = l0 + t * (l1 - l0); }
    }
  }

  // 1. held levels, along the stretches their boxes feed
  const points = new Map();
  for (const { hold, stretches, nodes } of D.fed) {
    const value = affine(hold.level, u, uLo, Vhat, acc);
    stretches.forEach((s, k) => {
      // (floatingVoltages: a withheld stretch is left to tier 3's chain, and no stretch takes a level from a
      // floating terminal's hold, which reads its voltage, the held one's or its source's: a contact link's
      // zero affinity read back from there is that voltage again, off by tier 1's interpolation alone, and
      // Newton would run twice from what is one start)
      if (chain && (chain.withheld.has(s) || chain.terminals.has(hold.terminal))) return;
      if (!points.has(s)) points.set(s, []);
      points.get(s).push([x[nodes[k]], value, n + hold.readback]);
    });
  }
  for (const [s, list] of points) {
    list.sort((a, b) => a[0] - b[0]);
    for (const r of D.stretches.lists[s]) { u[r] = interpolate(list, at(r)); known[r] = 1; }
  }

  // 2. φ̂
  const anchors = [];
  for (const h of holds) if (!h.neutral && h.kind === 'phi') anchors.push([x[h.node], affine(h.level, u, uLo, Vhat, acc)]);
  for (const st of stores) {
    // a plate's point of zero charge: its one-slot input at 0
    if (st.terminal < 0 || st.inputs.length !== 1 || st.inputs[0].form.slots.length !== 1) continue;
    const { slot, value } = pinned(st.inputs[0], Vhat, acc);
    anchors.push([at(slot), value]);
  }
  anchors.sort((a, b) => a[0] - b[0]);
  const mean = anchors.length ? anchors.reduce((t, [, v]) => t + v, 0) / anchors.length : 0;
  const neutralBox = new Map(holds.filter((h) => h.neutral).map((h) => [h.slot, h.box]));
  let lastRoot = NaN; // (the last box's neutral φ̂: where a box's guess has no value, its neighbour's root is tried first)
  const phiAt = (g) => {
    const box = chargeBox.get(neutralBox.get(g) ?? g) ?? [];
    const mobile = box.filter((st) => st.row >= 0);
    const levelled = mobile.filter((st) => isKnown(st.row));
    // neutral only where the box can be: charge of both signs in it, mobile or fixed
    const signs = new Set(box.filter((st) => st.row >= 0 || st.params[0] !== 0).map((st) => Math.sign(st.charge * (st.row >= 0 ? 1 : st.params[0]))));
    const both = signs.has(1) && signs.has(-1);
    if (levelled.length && both) {
      // (seeds: a charged store the projection will keep at its seed counts at it here, where the box keeps
      // another whose amount follows φ̂, so the start is neutral around what c0 put there, as 1.x's cold
      // start was. Counted at tier 1's level instead, a bar's hole packet, c0 for h⁺ alone, starts charged,
      // its electrons flat beneath it, and relaxes at the dielectric time ε/σ through a φ bump of volts,
      // taking several times the steps)
      // (not in a diffuse layer's edge box, whose excess would be the one to follow φ̂: there the guess stays
      // tier 1's, as 2b's charged levels do)
      const atSeed = seeds && !box.some((st) => st.isotherm) ? new Set(levelled.filter((st) => st.row < n && st.charge !== 0 && st.seed >= 0)) : null;
      if (atSeed && !levelled.some((st) => !atSeed.has(st))) atSeed.clear();
      const f = (phi) => {
        u[g] = phi;
        let q = 0;
        for (const st of box) q += st.charge * (atSeed?.has(st) ? st.seed : st.row < 0 || isKnown(st.row) ? storeAmount(st) : (st.seed || 0));
        return q;
      };
      const guess = anchors.length ? interpolate(anchors, at(g)) : 0;
      const phi = bisect(f, guess, lastRoot);
      if (Number.isFinite(phi)) { u[g] = phi; known[g] = 1; lastRoot = phi; return; }
    }
    // a screened bulk where the box can be neutral at all (charge of both signs in it, mobile or
    // fixed); a layer holding one sign only (holes alone between two plates) can't screen, and
    // starts on Laplace's line instead, whose concentrations stay those of its ends
    u[g] = mobile.length && both ? mean : anchors.length ? interpolate(anchors, at(g)) : 0;
    // (a plate's own box, whose charge no composition short of Debye–Hückel's fold would balance: the fall-back may have none at all where the last box's φ̂ has)
    if (Number.isFinite(lastRoot) && levelled.some((st) => Number.isNaN(storeAmount(st)))) u[g] = lastRoot;
    known[g] = 1;
    fellBack.add(g);
    if (!levelled.length) blind.add(g); else blind.delete(g);
  };
  const fellBack = new Set(), blind = new Set(); // (blind: placed knowing no level in its box, which tier 3a revisits)
  for (let g = 0; g < n; g++) if (L.kind[g] === 'phi' && !known[g]) phiAt(g);
  // (seeds: a box placed blind takes the φ̂ of the start without them, which its electrode's couple, at zero affinity, or a sealed ion set:
  // here each ion stays at its c0 at whatever φ̂ the box has, so nothing below would move it from the anchors' mean, and the projection would
  // start an electrode its couple's whole E° from rest, e^30 of its exchange current, which its Newton can't walk down)
  if (seeds && across && blind.size) {
    let rest = null;
    try { rest = coldStartOnce(model, Vhat, { reactionSeeds, across, voltages, chain }); } catch (error) { if (error.name !== 'StartError') throw error; }
    if (rest) for (const g of blind) if (Number.isFinite(rest.u[g])) u[g] = rest.u[g];
  }
  // 2b. a face plane (a φ̂ slot whose box holds no species of its own, only its face's charge) that tier 2
  // couldn't place by neutrality took the anchors' mean or Laplace's line, 0 where nothing pins φ̂: not
  // covariant under a global shift of φ̂ (two baths read by Cl⁻ put the bulk beside a squid membrane's face
  // at −57.5 and its planes at 0, and the cold solve stalls at the plane's φ row, where read by φ it
  // converges). Each such plane starts at its diffuse layer's bulk node's φ̂ (ψ = 0, the layer uncharged), as
  // tier 3a does after reactions
  const facePlane = (q) => q < n && L.kind[q] === 'phi' && !(chargeBox.get(q) ?? []).some((st) => st.row >= 0 && st.row < n && st.of === 'species');
  for (let g = 0; g < n; g++) {
    if (L.kind[g] !== 'phi' || facePlane(g)) continue;
    for (const st of chargeBox.get(neutralBox.get(g) ?? g) ?? []) {
      if (!st.isotherm) continue;
      for (const xin of st.inputs) for (const q of xin.form.slots) if (q !== g && facePlane(q) && fellBack.has(q)) { u[q] = u[g]; uLo[q] = 0; }
    }
  }

  // 2c. stretches between holds: a stretch fed by holds at two or more places at different levels, which no
  // reaction touches and whose boxes hold no fixed charge unless every store in them is a strictly neutral (ε
  // = 0) region's (a junction between baths: each ion's), with mixed (steady's retry where Newton from this
  // start stalls) takes concentrations mixed linearly in x between its holds', Henderson's profile, each
  // node's level its store's inverse at tier 2's φ̂; then φ̂ again by neutrality in the boxes it moved. (Tier
  // 1's levels, linear, mix the holds' concentrations geometrically: a CaCl₂ + MgCl₂ | LiCl junction's 1 nM
  // Li⁺ trace starts its left half up to 2e6× under the steady state's, whose profile is about linear in c,
  // and Newton's linearized flux there, D·c·∇δη, asks ~1e6 RT of the level to carry the right bath's Li⁺
  // through it. Not first: tier 1 is the start every converging cold solve was written against, and for
  // carriers whose levels differ by a bias, not a composition, it is the better guess.) (A charged frit, a
  // salt bridge's: a doped box under Poisson keeps tier 1's levels, since a linear mix across a depletion
  // region is no guess at it; a strictly neutral box re-solves its φ̂ by neutrality with the fixed charge, a
  // Donnan equilibrium with the mix, where skipped for its fixed charge an absent ion would start a dozen RT
  // under its steady level and Newton's corrections grow without bound. Its level is shared across the two
  // Donnan faces, a store each side at that side's φ̂.) Returned: mixable, [{ species, decades }] (the holds'
  // concentrations' span in decades at this start), which a stalled cold solve retries with, and names if
  // that stalls too.
  const reacting = new Set(), mixable = [], moved = new Set();
  for (const { col, terminals } of D.columns) if (!terminals.length) for (const s of col.keys()) if (s < D.ns) reacting.add(s);
  const ownStore = new Map();
  // The two half-boxes sharing a level at a face of the same material have one
  // concentration guess. Both charge boxes must be revisited after setting it.
  const shared = new Map();
  for (const st of stores) if (st.row >= 0 && !st.isotherm) {
    if (!ownStore.has(st.row)) ownStore.set(st.row, st);
    else {
      const first = ownStore.get(st.row);
      if (first && !shared.has(st.row) && st.law === first.law && st.box !== first.box && x[st.box] === x[first.box] &&
          st.measure > 0 && first.measure > 0 && Math.abs(storeAmount(st) / st.measure / (storeAmount(first) / first.measure) - 1) < 1e-12) shared.set(st.row, st);
      else ownStore.set(st.row, null);
    }
  }
  const strictRegion = (o) => { const k = /^region:(\d+)$/.exec(o.record)?.[1]; return k !== undefined && model.spec.materials[model.spec.regions[+k].material].epsr === 0; };
  // (every store on a level's row: at a Donnan face between two materials, a store each side, at
  // the sides' own φ̂)
  const rowStores = new Map();
  for (const st of stores) if (st.row >= 0 && st.row < n && !st.isotherm) { if (!rowStores.has(st.row)) rowStores.set(st.row, []); rowStores.get(st.row).push(st); }
  const fixedBox = (st) => {
    const box = st.gauss >= 0 ? chargeBox.get(st.gauss) ?? [] : [];
    return box.some((o) => o.row < 0 && o.params[0] !== 0) && !box.every(strictRegion);
  };
  for (const [s, list] of points) {
    if (list.length < 2 || reacting.has(s)) continue;
    const members = D.stretches.lists[s], each = members.map((r) => rowStores.get(r) ?? []), own = each.map((list) => list[0]);
    if (each.some((list) => !list.length || list.some((st) => !st.law.inverse || st.inputs.length !== 1 || !(st.measure > 0) || fixedBox(st)))) continue;
    // A bath endpoint has its own store at its own φ̂. For an external hold
    // without a store, estimate its concentration in the nearest member.
    const conc = list.map(([xk, value, row]) => {
      const held = ownStore.get(row);
      if (held && held.measure > 0) return storeAmount(held) / held.measure;
      let k = 0;
      members.forEach((r, q) => { if (Math.abs(at(r) - xk) < Math.abs(at(members[k]) - xk)) k = q; });
      const r = members[k], keep = u[r];
      u[r] = value;
      const c = storeAmount(own[k]) / own[k].measure;
      u[r] = keep;
      return c;
    });
    if (!conc.every((c) => c > 0 && Number.isFinite(c)) || conc.every((c) => c === conc[0])) continue;
    mixable.push({ species: L.species[members[0]], decades: Math.log10(conc.reduce((a, c) => Math.max(a, c), 0) / conc.reduce((a, c) => Math.min(a, c), Infinity)) });
    if (!mixed) continue;
    const mix = list.map(([xk], k) => [xk, conc[k]]);
    members.forEach((r, k) => {
      const st = own[k], f = st.inputs[0].form, j = Array.from(f.slots).indexOf(r);
      if (j < 0) return;
      u[r] = 0; uLo[r] = 0;
      const rest = affine(st.inputs[0], u, uLo, Vhat, acc);
      u[r] = (st.law.inverse(st.params, interpolate(mix, at(r)) * st.measure) - rest) / f.weights[j];
      for (const o of each[k]) if (o.gauss >= 0) moved.add(o.gauss);
    });
  }
  if (moved.size) for (let g = 0; g < n; g++) if (L.kind[g] === 'phi' && moved.has(neutralBox.get(g) ?? g)) phiAt(g);

  // 2b. (seeds: a start that will be projected onto its seeds, advance's from a null state) each seeded
  // neutral store's level where its amount is its seed, by its law's inverse: from tier 1's held level the
  // projection's Newton would climb an exponential's side about 1 RT an iteration, and a sphere starting at
  // 1e-12 against a held 1 needs more than its iterations. (A charged species' levels stay tier 1's: with a
  // diffuse layer beside its edge, its seed's level stalls the projection.)
  if (seeds) {
    for (const st of stores) {
      if (!(st.row >= 0 && st.row < n) || !(st.seed > 0) || !st.law.inverse || st.inputs.length !== 1 || st.charge !== 0) continue;
      const f = st.inputs[0].form, j = Array.from(f.slots).indexOf(st.row);
      if (j < 0) continue;
      u[st.row] = 0;
      const rest = affine(st.inputs[0], u, uLo, Vhat, acc);
      u[st.row] = (st.law.inverse(st.params, st.seed) - rest) / f.weights[j];
      uLo[st.row] = 0;
      known[st.row] = 1;
    }
  }

  // 3. levels a reaction fixes: a channel with one participant left unknown takes it at zero affinity (its
  // compiled affinity, held levels their holds'); with reactionSeeds (steady's retry where Newton from this
  // start fails) a neutral store the definition seeds (c0) takes its seed's level instead, each node its own:
  // a network driven far from every step's equilibrium chains zero affinities from its reservoirs, e^12 per
  // step in the Brusselator (X and Y started decades from a steady state at 1 and 1.5), and its c0 is the
  // user's own guess. (Not first: as the first start it moves starts that tests were written against, an HER
  // port's surface, barrier cells.) Returned: seedable, the species set at zero affinity that had seeds;
  // guessed, those that hadn't but would take one (a neutral store whose law reads its own level alone, where
  // a seed is its level), which a stalled cold solve names with c0; unseedable, those no seed would move (a
  // charged species, a metal's e⁻, a neutral one whose law reads others too), which it names without ("give
  // it c0" would be no advice)
  // (the species whose levels a zero affinity set, unseeded: a stalled cold solve names them, steady.js)
  const guessed = new Set(), seedable = new Set(), unseedable = new Set(), seedOf = new Map(), reacted = new Set();
  // (takes: a row whose stores would each take a seed as its level, whether it has one or not)
  const takes = new Set(), refuses = new Set();
  for (const st of stores) if (st.row >= 0 && st.row < n && st.seed > 0 && st.law.inverse && st.inputs.length === 1 && st.charge === 0) seedOf.set(st.row, st);
  for (const st of stores) if (st.row >= 0 && st.row < n && !st.isotherm) (st.law.inverse && st.inputs.length === 1 && st.charge === 0 ? takes : refuses).add(st.row);
  const seedLevel = (r) => {
    const st = seedOf.get(r), f = st.inputs[0].form, j = Array.from(f.slots).indexOf(r);
    if (j < 0) return false;
    u[r] = 0;
    const rest = affine(st.inputs[0], u, uLo, Vhat, acc);
    u[r] = (st.law.inverse(st.params, st.seed) - rest) / f.weights[j];
    return true;
  };
  // (seeds: a charged store the projection keeps at its seed, its compartment unheld and its box holding no
  // diffuse layer's excess, starts at its seed's level where a reaction would set it, as tier 2b's neutral
  // ones do; tier 2's neutrality already counted it at its seed. At zero affinity instead, a trace of Fe²⁺ at
  // 1e-6 mol/m³ beside an iron port would start some 20 RT above its seed, and the projection's Newton walk
  // the exponential down at 1 RT an iteration, past its cap)
  const chargedSeed = new Map();
  if (seeds) {
    const closedFree = new Set((L.closures ?? []).filter((cl) => cl.free >= 0).map((cl) => cl.free));
    const held = (r) => D.compartments.lists[D.compartments.id[r]].some((q) => q >= n);
    for (const st of stores) {
      if (!(st.row >= 0 && st.row < n) || !(st.seed > 0) || !st.law.inverse || st.inputs.length !== 1 || st.charge === 0 || st.isotherm) continue;
      if (closedFree.has(st.row) || held(st.row) || (chargeBox.get(st.gauss) ?? []).some((o) => o.isotherm)) continue;
      if (!chargedSeed.has(st.row)) chargedSeed.set(st.row, []);
      chargedSeed.get(st.row).push(st);
    }
  }
  // (a row two stores share, the half-boxes either side of a face between two regions, at the level that
  // holds their seeds' total, which is what the projection keeps there: otherwise every stretch that runs
  // through such faces, a ring template's Fe²⁺, OH⁻ and H⁺, would start at zero affinity)
  const chargedLevel = (r) => {
    const own = chargedSeed.get(r), st = own[0], f = st.inputs[0].form, j = Array.from(f.slots).indexOf(r);
    if (j < 0) return false;
    u[r] = 0;
    uLo[r] = 0;
    const rest = affine(st.inputs[0], u, uLo, Vhat, acc);
    u[r] = (st.law.inverse(st.params, st.seed) - rest) / f.weights[j];
    if (own.length > 1) {
      const total = own.reduce((t, o) => t + o.seed, 0);
      u[r] = bisect((eta) => { u[r] = eta; return total - own.reduce((t, o) => t + storeAmount(o), 0); }, u[r]);
    }
    return Number.isFinite(u[r]);
  };
  const chainReactions = () => { for (let changed = true; changed;) {
    changed = false;
    for (const c of channels) {
      if (c.carries !== 'species' || c.ends.length < 2) continue;
      // (floatingVoltages: nothing chains from a floating terminal's own voltage or holds)
      if (chain && (Array.from(c.A.form.slots).some((q) => chain.slots.has(q)) || c.readback.some(({ h }) => chain.terminals.has(L.readbacks[h].terminal)))) continue;
      const open = Array.from(c.rows).filter((r) => !known[r]);
      if (open.length !== 1) continue;
      const r = open[0], j = c.rows.indexOf(r), members = D.stretches.lists[D.stretches.id[r]];
      if (seeds && members.every((m) => chargedSeed.has(m)) && members.every(chargedLevel)) {
        for (const m of members) known[m] = 1;
        changed = true;
        continue;
      }
      if (reactionSeeds && members.every((m) => seedOf.has(m))) {
        const ok = members.map(seedLevel).every(Boolean);
        if (ok) { for (const m of members) known[m] = 1; changed = true; continue; }
      }
      u[r] = 0;
      const rest = affine(c.A, u, uLo, Vhat, acc);
      for (const m of members) { u[m] = rest / c.stoich[j]; known[m] = 1; } // (its affinity's ν, the declared one, not the scattered)
      if (L.species?.[r] >= 0) (members.every((m) => seedOf.has(m)) ? seedable : members.every((m) => takes.has(m) && !refuses.has(m)) ? guessed : unseedable).add(L.species[r]);
      for (const m of members) reacted.add(m);
      changed = true;
    }
  } };
  chainReactions();
  // 3a. φ̂ again where tier 3 set a charged level, by the bulk's neutrality, each face plane beside the box
  // at its φ̂. (Two solid couples that set A⁺ at both electrodes, with A⁺ + G³⁺ = AG⁴⁺ and AG⁴⁺ + 3e⁻ = A⁺
  // chaining G³⁺ and AG⁴⁺ from it, in water at ε = 0 whose φ̂ tier 2 left at 0, no level there known yet,
  // would start A⁺ astronomically concentrated and Newton's linear solve lose every digit. Counted with the
  // diffuse excess, the edge box would take all of an ion in its two edge nodes, its plane left at 0.)
  // Without { neutral }, the boxes tier 2 placed blind (no level in them known yet: the anchors' mean, a
  // guess that knew nothing of the box) are revisited on the first start, the others only on the retry: a
  // stack of Li cells' electrolytes sit blind at the anchors' 0 while tier 3 chains Li⁺ up ~130 RT a cell
  // through the plates. A box tier 2 did place by neutrality, its levels known, keeps that start, which every
  // converging cold solve was written against.
  const recharged = new Set();
  for (const st of stores) if (st.row >= 0 && st.row < n && st.charge !== 0 && reacted.has(st.row) && st.gauss >= 0) recharged.add(st.gauss);
  if (recharged.size && (neutral || blind.size)) {
    // (a face plane: a φ̂ slot whose box holds no species of its own, only its face's charge, which a metal's
    // face holds as its electrons' excess, a store straddling the face: counted as the box's own, a metal
    // face's planes would stay at tier 2's 0 while its electrolyte's φ̂ moves tens of RT)
    const plane = (q) => q < n && L.kind[q] === 'phi' && !(chargeBox.get(q) ?? []).some((st) => st.row >= 0 && st.row < n && st.of === 'species' && !st.straddles);
    for (let g = 0; g < n; g++) {
      if (L.kind[g] !== 'phi' || !recharged.has(neutralBox.get(g) ?? g) || !(neutral || blind.has(g))) continue;
      const box = chargeBox.get(neutralBox.get(g) ?? g) ?? [], bulk = box.filter((st) => !st.isotherm);
      const f = (phi) => {
        u[g] = phi;
        let q = 0;
        for (const st of bulk) q += st.charge * (st.row < 0 || isKnown(st.row) ? storeAmount(st) : (st.seed || 0));
        return q;
      };
      const keep = u[g], phi = bisect(f, keep);
      u[g] = Number.isFinite(phi) ? phi : keep;
      for (const st of box) if (st.isotherm) for (const x of st.inputs) for (const q of x.form.slots) if (q !== g && plane(q)) { u[q] = u[g]; uLo[q] = 0; }
    }
  }

  // 3a′. a box still blind, in a region that a sealed ion reaches from boxes whose φ̂ is placed (a Daniell cell's copper side, SO₄²⁻ alone
  // crossing its separator): the φ̂ at which that ion, at its seed there, has the level its seeds have in the placed ones. At rest one level runs
  // through both, so this is the junction's own step; left at the anchors' mean, the copper's ions read tens of RT off it, and the floating
  // terminal's voltage with them. The ion that screens most, where several do. With { across: true }, steady's and advance's retry where Newton
  // from the plain start stalls
  if (across && blind.size) {
    const placed = (g) => !blind.has(g) || recharged.has(g), zeta = (st) => st.law.inverse(st.params, st.seed);
    const bridges = [];
    for (const members of D.stretches.lists) {
      if (members.some((r) => known[r])) continue;
      const own = stores.filter((st) => st.row >= 0 && members.includes(st.row) && st.of === 'species' && !st.isotherm && st.charge !== 0 && st.seed > 0 && st.law.inverse && st.inputs.length === 1 && L.kind[st.gauss] === 'phi');
      const from = own.filter((st) => placed(st.gauss)), to = own.filter((st) => !placed(st.gauss));
      if (from.length && to.length) bridges.push({ from, to, weight: own.reduce((t, st) => t + st.charge * st.charge * st.seed, 0) });
    }
    // (η = (ζ − rest)/w, its input's other terms at the φ̂ the box has)
    const levelAt = (st) => { const f = st.inputs[0].form, j = Array.from(f.slots).indexOf(st.row); u[st.row] = 0; uLo[st.row] = 0; return (zeta(st) - affine(st.inputs[0], u, uLo, Vhat, acc)) / f.weights[j]; };
    // (each face plane beside a box goes with it, its diffuse layer uncharged, as 3a's)
    const plane = (q) => q < n && L.kind[q] === 'phi' && !(chargeBox.get(q) ?? []).some((st) => st.row >= 0 && st.row < n && st.of === 'species' && !st.straddles);
    for (const { from, to } of bridges.sort((p, q) => q.weight - p.weight)) {
      const amount = from.reduce((t, st) => t + st.seed, 0), level = from.reduce((t, st) => t + levelAt(st) * st.seed, 0) / amount;
      for (const st of to) {
        if (!blind.has(st.gauss)) continue;
        const phi = u[st.gauss] + (level - levelAt(st)) / st.charge;
        if (!Number.isFinite(phi)) continue;
        blind.delete(st.gauss);
        u[st.gauss] = phi;
        uLo[st.gauss] = 0;
        for (const o of chargeBox.get(st.gauss) ?? []) if (o.isotherm) for (const xin of o.inputs) for (const q of xin.form.slots) if (q !== st.gauss && plane(q)) { u[q] = phi; uLo[q] = 0; }
      }
    }
  }

  const closures = L.closures ?? [];
  // 3b. a lattice's sites shared by species no level knows yet (a port's surface, features.js): each
  // species' level from the seeds together, ζ_a = ln(c_a/(c_max − Σc)) + ln(c_max/c_ref,a), each store's
  // amount its seed (one store alone can't say its level: its amount reads its partners' too)
  {
    const groups = new Map();
    for (const st of stores) if (st.statistic && st.law.name === 'statistics' && st.params[2] === 3 && st.row >= 0 && st.row < n) {
      if (!groups.has(st.statistic)) groups.set(st.statistic, []);
      groups.get(st.statistic).push(st);
    }
    for (const group of groups.values()) {
      const p = group[0].params, measure = p[0], cMax = p[4];
      if (group.length !== p[3] || group.some((st) => known[st.row] || !(st.seed > 0))) continue;
      const free = cMax - group.reduce((t, st) => t + st.seed / measure, 0);
      if (!(free > 0)) continue;
      for (const st of group) {
        const a = st.params[1], zeta = Math.log(st.seed / measure / free) + Math.log(cMax / p[5 + a]);
        const f = st.inputs[0].form, j = Array.from(f.slots).indexOf(st.row);
        if (j < 0) continue;
        u[st.row] = 0;
        const rest = affine(st.inputs[0], u, uLo, Vhat, acc);
        for (const m of D.stretches.lists[D.stretches.id[st.row]]) { u[m] = (zeta - rest) / f.weights[j]; uLo[m] = 0; known[m] = 1; }
      }
    }
  }

  // 4. closed stretches: one flat level holding the seeds' total, which is the stretch's amount
  const seeded = new Float64Array(D.stretches.lists.length).fill(NaN);
  sites(model, u, uLo, Vhat, known, seeded, X, slope);
  for (const [s, members] of D.stretches.lists.entries()) {
    if (members.every((r) => known[r])) continue;
    // (seeds: a sealed charged species the projection keeps node by node at its seeds starts at each node's
    // own, as tier 3's chargedLevel does where a reaction would set it: flat at its seeds' total instead, a
    // salt bridge's 1e-6 mol/m³ trace of K⁺ in 0.1 M HCl beside 3.5 M KCl would start ~20 RT above its seed,
    // and the projection's Newton walk down the exponential past its cap)
    if (seeds && members.every((m) => chargedSeed.has(m)) && members.every(chargedLevel)) {
      for (const m of members) known[m] = 1;
      seeded[s] = members.reduce((t, m) => t + chargedSeed.get(m).reduce((q, o) => q + o.seed, 0), 0);
      continue;
    }
    // (a diffuse layer's excess, an isotherm's store, is no inventory of its own: nearly 0 at the start)
    const own = stores.filter((st) => st.row >= 0 && st.row < n && members.includes(st.row) && !st.isotherm);
    // (a signed store, a floating conductor's face charge, seeds any finite amount: 0, uncharged)
    const unseeded = own.find((st) => !(st.seed > 0 || (st.law.signed && Number.isFinite(st.seed))));
    if ((unseeded || !own.length) && chain) continue; // (floatingVoltages: a withheld stretch with no store of its own, a collector's, says nothing) // (floatingVoltages reads what it can; the start proper refuses)
    if (unseeded) {
      const st = unseeded, i = /^amount@\d+:(\d+)$/.exec(st.id)?.[1], c0 = i === undefined ? 'c0' : `c0['${model.spec.species[i].name}']`;
      throw new StartError(`${st.record}: ${st.id} is sealed in (nothing reaches its stretch), so its starting amount must be given (the region's ${c0})`, i !== undefined && { how: 'c0', species: +i, node: st.box });
    }
    const total = own.reduce((t, st) => t + st.seed, 0);
    seeded[s] = total;
    const f = (eta) => {
      for (const r of members) u[r] = eta;
      let a = 0;
      for (const st of own) a += storeAmount(st);
      return total - a;
    };
    // total − amount(η) decreases in η; guess the first store's own inverse, where it has one (a model of
    // several species has none: statStore's inverse is NaN there, and from a NaN guess every probe would be
    // NaN, a sealed KCl under Debye–Hückel refusing its cold start where f changes sign between η = −1 and 0)
    f(0);
    const first = own[0], rest = affine(first.inputs[0], u, uLo, Vhat, acc);
    const inverse = first.law.inverse ? first.law.inverse(first.params, first.seed) - rest : NaN;
    const level = bisect(f, Number.isFinite(inverse) ? inverse : 0);
    if (!Number.isFinite(level) && chain) continue;
    if (!Number.isFinite(level)) {
      // (a sealed ion inside a statistics model whose composition reads its partners too: at the start's φ̂
      // no level of its own gives one, Debye–Hückel's HCl + KCl with K⁺ sealed, where a start carried in from
      // the ideal solution solves)
      const modelled = own.some((st) => st.law.name === 'statistics') && [-20, 0, 20].every((e) => Number.isNaN(f(e)));
      throw new StartError(`${own[0]?.record}: ${own[0]?.id} is sealed in, and no level of its stretch holds its starting amount${modelled ? ": its statistics model has no composition at any of its levels beside the others' at the start's φ̂ (its activity reads the model's every species). The device may still have a steady state: solve it with the model left out, then edit the model in and carry that state (const d = dev.edit({ 'materials/<material>/statistics': [...] }); d.solve({ from: d.carry(r) }))" : ''}`, modelled && { how: 'statistics' });
    }
    for (const r of members) { u[r] = level; known[r] = 1; }
  }
  // (floatingVoltages: and once more after the inventories, so a withheld stretch a reaction joins to a
  // sealed one takes its level at zero affinity with that inventory: an insertion host's collector held at I
  // = 0, its e⁻ joined by Li⁺ + e⁻ = Li to the Li its c0 holds, reads nothing in the pass, and started at the
  // port's 0 V the proper start would chain Li from there and fill the host)
  if (chain) {
    chainReactions();
    return { u, uLo, known, reacted };
  }
  // 5. states (a gate's fraction): its modulating channel's zero at the levels above, r(lo)/(r(lo) −
  // r(hi)) (exact where the rate is affine in the state, a gate's α(1 − x) − βx), within its bounds
  for (const c of channels) {
    if (c.secondLaw !== 'modulating' || c.rows.length !== 1) continue;
    const s = c.rows[0], [lo, hi] = c.bounds;
    const rate = (v) => {
      u[s] = v;
      for (let k = 0; k < c.inputs.length; k++) X[k] = affine(c.inputs[k], u, uLo, Vhat, acc);
      return c.nu[0] * c.law.value(c.params, X.subarray(0, c.inputs.length), slope);
    };
    const rLo = rate(lo), rHi = rate(hi);
    u[s] = rLo - rHi > 0 ? Math.min(hi, Math.max(lo, lo + ((hi - lo) * rLo) / (rLo - rHi))) : 0.5 * (lo + hi);
    known[s] = 1;
  }
  // 6. a mixture's closures: the free species' amount its closure leaves, Σ w·n + Σ w·u + constant = 0
  for (const cl of closures) {
    if (cl.free < 0) continue; // (a relation: tier 7)
    const own = cl.stores.find(({ store }) => store.row === cl.free), sum = (pick) => cl.stores.reduce((t, { store, w }) => (store !== own.store && pick(store) ? t + w * storeAmount(store) : t), 0);
    let given = cl.constant;
    for (const [t, w] of cl.terms) given += w * (u[t] + uLo[t]);
    const loose = (st) => st.row < n && st.law.name === 'ideal';
    // (what a contact holds there, and what is guessed: a level carried from the far end, where that species is most of the mixture, may ask for more room than the held ones
    // leave, acetone and methanol below stagnant air. The guessed ones then share the room with the free species, half of it theirs)
    const room = -(given + sum((st) => !loose(st))), asked = sum(loose), crowded = room > 0 && asked >= room;
    if (crowded) for (const { store } of cl.stores) if (store !== own.store && loose(store)) { const f = store.inputs[0].form, j = Array.from(f.slots).indexOf(store.row); u[store.row] += Math.log(room / (2 * asked)) / f.weights[j]; }
    const amount = (room - (crowded ? room / 2 : asked)) / own.w, st = own.store, f = st.inputs[0].form, j = Array.from(f.slots).indexOf(st.row);
    if (!(amount > 0)) throw new StartError(`${st.record}: the other species at node ${L.node[st.row]} fill its closure's volume (${st.id}'s amount there would be ${amount.toPrecision(3)}): a starting composition the closure can't hold`, { how: 'crowded', node: st.box });
    u[st.row] = 0;
    const others = affine(st.inputs[0], u, uLo, Vhat, acc);
    u[st.row] = (st.law.inverse(st.params, amount) - others) / f.weights[j];
    uLo[st.row] = 0;
  }
  // 7. a liquid's closure's pressure (layout's relations, features.js mixturePlan): each reservoir's λ̃
  // by its closure (its levels held, Σ w·n(λ̃) + constant = 0, decreasing in λ̃: bisection), then the
  // region's p̃ by its first reservoir's relation (0 with no reservoir: the projection pins it there,
  // step-start.js, and Newton finds it), then each other node's λ̃ by its relation, v̄_max·Σn + vol·λ̃ =
  // vol·p̃, every unheld level of that node moved by its share (v̄/v̄_max)·λ̃ so its store keeps its amount
  {
    const atReservoir = relations.filter((cl) => !cl.terms.length);
    const own = (cl) => cl.terms.find(([t]) => t === cl.slot)?.[1];
    const total = (cl) => { let a = cl.constant; for (const { store, w } of cl.stores) a += w * storeAmount(store); for (const [t, w] of cl.terms) if (t !== cl.slot) a += w * (u[t] + uLo[t]); return a; };
    for (const cl of atReservoir) reservoirLambda(cl);
    const isGlobal = (cl) => L.block[cl.slot] < 0;
    for (const cl of relations) if (cl.terms.length && isGlobal(cl)) { u[cl.slot] = 0; uLo[cl.slot] = 0; u[cl.slot] = -total(cl) / own(cl); }
    for (const cl of relations) {
      if (!cl.terms.length || isGlobal(cl)) continue;
      // (its node's every unheld level moved with it, so each store keeps the amount the tiers above gave it)
      const before = u[cl.slot] + uLo[cl.slot];
      const lam = -total(cl) / own(cl), shift = lam - before; // (the amounts as they are; its own term apart)
      uLo[cl.slot] = 0;
      u[cl.slot] = lam;
      const node = L.node[cl.slot];
      for (const store of stores) {
        if (store.box !== node || !store.inputs[0]) continue;
        const fm = store.inputs[0].form, j = Array.from(fm.slots).indexOf(cl.slot), e = Array.from(fm.slots).indexOf(store.row);
        if (j < 0 || e < 0 || !(store.row < n)) continue;
        u[store.row] -= (fm.weights[j] * shift) / fm.weights[e];
      }
    }
  }
  // a start beyond a double's range is a device the slice can't represent: say which store
  for (const st of stores) {
    const a = storeAmount(st);
    if (!Number.isFinite(a)) {
      const level = st.inputs[0] ? affine(st.inputs[0], u, uLo, Vhat, acc) : NaN;
      // (Debye–Hückel past its fold: no composition on its dilute branch at that level, statistics.js)
      if (st.law.name === 'statistics' && st.params[2] === 5) {
        // (said of the start, not the device: near the fold the window of φ̂ holding a composition narrows
        // under the start's scan, ±0.0027 RT at 0.9 of HCl's fold, where a start carried in from the ideal
        // solution solves)
        throw new StartError(`${st.record}: ${st.id} has no composition at ζ = ${level.toPrecision(4)} on Debye–Hückel's dilute branch at the cold start's levels: past its fold there (the activity coefficients' convexity limit, where ∂c/∂ζ diverges; statistics.js). Either the device's own levels are past it (a smaller ionic strength, or a larger distance of closest approach a), or only the start's guess is: near the fold the window of φ̂ that holds a composition narrows below the start's scan. A start carried in from the ideal solution reaches it there: solve with the model left out, then edit it in and carry that state (const d = dev.edit({ 'materials/<material>/statistics': [...] }); d.solve({ from: d.carry(r) }))`, { how: 'statistics' });
      }
      throw new StartError(`${st.record}: ${st.id} starts at c_ref·e^${level.toFixed(0)}, beyond any density (a double holds e^709): a held level that far from its band at the start`, { how: 'level', species: st.species, node: st.box });
    }
  }
  return { u, uLo, seeded, guessed: [...guessed], seedable: [...seedable], unseedable: [...unseedable], mixable, recharged: recharged.size };
}
