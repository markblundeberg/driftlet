// stress: random but plausible devices (bench/families.js: 1.x's bench/stress.js's six families as 2.0
// definitions), each put through what a user would do with it, through the public API (compile and
// its six verbs): a cold solve, a bias sweep, a solve behind a resistance, a held current, a transient
// after a step, an impedance.
// Every result is judged by a second route, never by its own say-so: the kit's check(r) (each
// species' ledger and the second law's from the compiled channels; a stepped state's conserved
// amounts), the same device twice as fine and with its species reversed (check's grid and order),
// test/consistency.js (the drivers against each other at one steady state: Y(0) against fresh
// solves and against branch, a mode's decay against advance, the amounts along both), and invariants
// that hold whatever the device: flat levels at equilibrium, a warm sweep and a cold solve agreeing, a
// held current landing on its target, a passive impedance about equilibrium. Every case comes from
// its family and index alone, so a failure reruns on its own, and case k is 1.x's case k (the same
// draws), so 1.x's bench/stress.js runs the same device.
//
//   npm run stress                       every family, 40 cases each (--jobs 4)
//   npm run stress -- --n 200            more cases
//   npm run stress -- --n 0 --wider 200  the wider families alone (bench/families.js's second list: hosts, membranes, …)
//   npm run stress -- --n 100 --from 1000  cases 1000 to 1099 of each: fresh draws
//   npm run stress -- semi 17            one case, with its definition and what went wrong
//   npm run stress -- semi 17 --def f    …and write its definition and plan to f
//   npm run stress -- --save             write the summary as bench/stress.json
//   npm run stress -- --check            every family at the summary's n; fails (exit 1) on any
//                                         scenario that fails where the summary has it passing
//                                         (--against f: another summary)
//
// A scenario is 'ok', a failure (its message, with the numbers), or, where check(r) or a
// consistency check couldn't decide, 'ok' counted as unsure (listed with --unsure: a grid check with
// nothing above its floor, a mode the terminal can't see). Every 'not yet' refusal (a 2.0.0 feature
// still to land) fails as what it is, a build that threw, so a feature that lands shows here.

import { readFileSync, writeFileSync } from 'node:fs';
import { compile } from '../src/index.js';
import { check } from '../src/kit.js';
import { ownerOf } from '../src/api.js';
import { stateModel } from '../src/carry.js';
import { checkConsistency } from '../test/consistency.js';
import { families as six, wider, rng, hash, T } from './families.js';
import { GAS_CONSTANT, FARADAY } from '../src/constants.js';

const argv = process.argv.slice(2);
const flag = (name, dflt) => {
  const k = argv.indexOf(`--${name}`);
  return k >= 0 ? argv[k + 1] : dflt;
};
const checking = argv.includes('--check'), saved = checking ? JSON.parse(readFileSync(flag('against') ?? new URL('./stress.json', import.meta.url), 'utf8')) : null;
const families = { ...six, ...wider }, save = argv.includes('--save'), showUnsure = argv.includes('--unsure');
// (1.x's six at the summary's n, the wider ones at their own: --wider)
const N = +flag('n', checking ? saved.n : 40), W = +flag('wider', flag('n', checking ? saved.wider : 40)), nOf = (family) => (family in wider ? W : N), FROM = +flag('from', 0);
const positional = argv.filter((a, k) => !a.startsWith('--') && !(k > 0 && ['--n', '--from', '--wider', '--def', '--against', '--jobs', '--cases'].includes(argv[k - 1])));
const [onlyFamily, onlyCase] = [positional[0], positional[1] === undefined ? undefined : +positional[1]];

const RT = GAS_CONSTANT * T;
// (a call's own budget, in steps not milliseconds, so a run is the same on any machine: 1.x's 4 s
// budget made 'too slow' a property of the runner. 5000 attempts: at 20000 the same 40 cases a family
// passed and failed alike, in twice the time, the failing transients spending minutes each)
const ADVANCE = { numerics: { maxAttempts: 5000 } };
// a series resistance as a multiple of the device's own at its bias, and where the source is (scenario 3a)
const R_DRIVES = [['×1e-3', 1e-3, 'bias'], ['×1', 1, 'bias'], ['×1e3', 1e3, 'bias'], ['load to 0 V ×1e3', 1e3, 'ground']];

// --- how a result is judged
const first = (e) => String(e?.message ?? e).split('\n')[0].slice(0, 200);
class Unsure { constructor(note) { this.note = note; } }
// check(r) without refinement: every item but grid and order (those run once per case, below)
function judged(r) {
  if (!r.ok) return `not ok: ${first(r.detail ?? r.reason)}`;
  const c = check(r, { refine: false });
  return c.items.filter((it) => it.ok === false).map((it) => `${it.name}: ${it.summary}`).join('; ');
}
const flatness = (r) => {
  let worst = 0;
  // (a trap's states can't move, so neither has a level from one layer to the next: their difference does, the carrier's)
  const still = (name) => Object.values(ownerOf(r).device.definition.materials ?? {}).some((m) => m.species?.[name]?.D === 0);
  for (const name of Object.keys(r.mu)) {
    if (still(name)) continue;
    let lo = Infinity, hi = -Infinity;
    for (const v of r.mu[name]) if (Number.isFinite(v)) (lo = Math.min(lo, v)), (hi = Math.max(hi, v));
    if (hi >= lo) worst = Math.max(worst, (hi - lo) / RT);
  }
  return worst;
};
const gross = (r) => Math.max(...Object.values(r.terminals).map((t) => Math.abs(t.current)));
// (to 1e-6, or 0.1 nA/m²: a GaAs junction's reverse leakage without recombination is 1e-11 A/m², beyond
// what its solves resolve; 1.x's)
// (area: a wire's or a ball's currents are totals through it, plan.area)
let area = 1;
const sameCurrent = (a, b, scale) => Math.abs(a - b) <= 1e-6 * Math.max(Math.abs(a), Math.abs(b), scale) + 1e-10 * area;
const sameTerminals = (a, b, what) => {
  const g = gross(b);
  for (const [name, t] of Object.entries(b.terminals)) {
    const u = a.terminals[name];
    if (!sameCurrent(u.current, t.current, g * 1e-3)) return `${name}: ${u.current} ${what[0]}, ${t.current} ${what[1]} (A/m²)`;
    if (Math.abs(u.V - t.V) > 1e-6) return `${name}: ${u.V} V ${what[0]}, ${t.V} V ${what[1]}`;
  }
  return '';
};
// the result's compiled model and its state, for consistency.js (which drives src directly)
const internal = (r) => {
  const { model } = ownerOf(r);
  return { model: stateModel(model, r.state) ?? model, state: r.state };
};
// consistency.js's checks in three scenarios, so a known failure of one (the decay's instrument at
// its rounding) can't hide a new failure of another: 'Y(0)' (Y(0), or Z(0) at a held current,
// against fresh solves and against branch), 'modes' (the leading mode, its decay against advance,
// its pole), 'amounts' (the conserved amounts along branch and advance)
const GROUP = (name) => (/^[YZ]\(0\)/.test(name) ? 'Y(0)' : /^amounts/.test(name) ? 'amounts' : 'modes');
function consistent(r, terminal, note) {
  const { model, state } = internal(r);
  const c = checkConsistency(model, state, { terminal });
  for (const g of ['Y(0)', 'modes', 'amounts']) {
    const checks = c.checks.filter((x) => GROUP(x.name) === g);
    if (!checks.length) continue; // (nothing of the kind to check: no conserved amount, say)
    const bad = checks.filter((x) => x.pass === false), skipped = checks.filter((x) => x.pass === null);
    note(`consistency: ${g}`, bad.length ? bad.map((x) => `${x.name}: ${x.note ?? ''} value ${x.value} vs ${x.reference} (error ${x.error?.toExponential?.(2)}, tol ${x.tol?.toExponential?.(2)})`).join('; ')
      : skipped.length ? new Unsure(skipped.map((x) => `${x.name}: ${x.note}`).join('; ')) : '');
  }
}
// (a consistency run that threw, or had no state to start from: each of its scenarios says so)
function consistency(note, r, terminal) {
  try {
    if (!r?.ok) for (const g of ['Y(0)', 'modes', 'amounts']) note(`consistency: ${g}`, new Unsure('no steady state'));
    else consistent(r, terminal, note);
  } catch (e) {
    for (const g of ['Y(0)', 'modes', 'amounts']) note(`consistency: ${g}`, `threw: ${e?.name ?? ''} ${first(e)}`);
  }
}

function runCase(family, k) {
  const r = rng(hash(family) + k), { def, params, plan } = families[family](r), out = { family, k, params, plan, scenarios: {} };
  area = plan.area ?? 1;
  if (flag('def')) writeFileSync(flag('def'), JSON.stringify({ def, plan }, null, 1));
  const note = (name, v) => (out.scenarios[name] = v instanceof Unsure ? { unsure: v.note } : v || 'ok');
  out.ms = {};
  const attempt = (name, fn) => {
    const t = performance.now();
    try {
      note(name, fn());
    } catch (e) {
      note(name, `threw: ${e?.name ?? ''} ${first(e)}`);
    }
    out.ms[name] = Math.round(performance.now() - t);
  };
  let dev;
  try {
    dev = compile(def);
  } catch (e) {
    note('build', `threw: ${e?.name ?? ''} ${first(e)}`);
    return out;
  }
  const side = plan.side, at = (V) => ({ V: { [side]: V } });
  if (plan.transientOnly) {
    let steady;
    attempt('steady', () => judged((steady = dev.solve())));
    // (at the floating bath, held at I = 0: Z(0) against dV/dI over fresh solves and against branch;
    // at the voltage-held one Kirchhoff makes Y zero, and impedance says so)
    if (plan.floating) consistency(note, steady, plan.floating);
    attempt('transient', () => {
      const s = dev.advance({ by: plan.t, ...ADVANCE });
      if (!s.ok) return `failed: ${first(s.detail ?? s.reason)}`;
      return judged(s);
    });
    return out;
  }
  // A cell whose electrodes aren't alike is biased from its open circuit: at 0 V, a silver electrode
  // against a bath of nitrate sits 0.8 V from Ag⁺/Ag and dissolves until the cell holds 1e13 mol/m³.
  let V0 = 0;
  if (plan.relative) {
    let o;
    try {
      o = dev.solve({ I: { [side]: 0 } });
    } catch (e) {
      note('open circuit', `threw: ${e?.name ?? ''} ${first(e)}`);
      return out;
    }
    if (!o.ok) return note('open circuit', `not ok: ${first(o.detail ?? o.reason)}`), out;
    note('open circuit', judged(o));
    V0 = o.terminals[side].V;
    out.V0 = V0;
  }
  // 1. Cold, at no bias: equilibrium where nothing drives it.
  let rest;
  attempt('cold at 0 V', () => {
    rest = dev.solve(at(V0));
    const bad = judged(rest);
    if (bad || !plan.equilibrium) return bad;
    const f = flatness(rest);
    if (f > 1e-6) return `not equilibrium: a level varies by ${f.toExponential(1)} RT`;
    if (gross(rest) > 1e-9 * area) return `a current at equilibrium: ${gross(rest) / area} A/m²`;
    return '';
  });
  // 2. Cold, at a bias; the same device twice as fine, and with its species listed in reverse
  // (check's grid and order: nothing may depend on the order, and the answer is the grid's to 1%).
  let cold;
  attempt('cold at bias', () => judged((cold = dev.solve(at(V0 + plan.V)))));
  if (cold?.ok) {
    let items;
    const t = performance.now();
    try {
      items = check(cold).items;
    } catch (e) {
      items = [{ name: 'grid', ok: false, summary: `threw: ${first(e)}` }, { name: 'order', ok: false, summary: `threw: ${first(e)}` }];
    }
    for (const [scenario, name] of [['grid', 'grid'], ['species order', 'order']]) {
      const it = items.find((x) => x.name === name);
      note(scenario, !it ? 'check(r) gave no item' : it.ok === false ? it.summary : it.ok === null ? new Unsure(it.summary) : '');
    }
    out.ms['grid, order'] = Math.round(performance.now() - t);
    consistency(note, cold, side);
  }
  // 3. Warm, swept there in steps of 0.1 V at most, and the same answer.
  attempt('warm sweep', () => {
    let s = dev.solve(at(V0));
    if (!s.ok) return `not ok at the start: ${first(s.detail ?? s.reason)}`;
    const n = Math.max(1, Math.ceil(Math.abs(plan.V) / 0.1));
    for (let j = 1; j <= n; j++) {
      s = dev.solve({ from: s, ...at(V0 + (plan.V * j) / n) });
      if (!s.ok) return `not ok at ${((plan.V * j) / n).toFixed(3)} V: ${first(s.detail ?? s.reason)}`;
    }
    const bad = judged(s);
    if (bad || !cold?.ok) return bad;
    const same = sameTerminals(s, cold, ['warm', 'cold']);
    if (same) return same;
    const D = (x) => x.interfaces[plan.gate].displacement;
    if (plan.cap && Math.abs(D(s) - D(cold)) > 1e-6 * plan.cap) return `gate charge warm ${D(s)} vs cold ${D(cold)} C/m²`;
    return '';
  });
  // 3a. Behind a resistance, cold: the source at the bias, R at 1e-3, 1 and 1e3 times the device's
  // own resistance there (its chord from rest to the bias: nearly held, the load line through the
  // middle, nearly open). Judged three ways: check(r); Ohm's law on the resistor, I = (V_s − V)/R;
  // and the same device held, cold, at the terminal's V found, which must pass the same currents. A
  // device that passes nothing at its bias (a capacitor, a closed cell) is taken at 1e6 Ω·m², so its
  // three are large against any wire. A cell biased from its open circuit V0 has a fourth: a load to
  // 0 V across it at 1e3 times its resistance, the terminal near V0 and the source volts from it (a
  // battery run down through a resistor; refusals-c's three, react 9, 24 and 66, refused there with
  // the open circuit at -4.5 V solving).
  const drives = plan.noSeriesR ? [] : R_DRIVES.filter(([, , at]) => at === 'bias' || (plan.relative && !plan.noLoad));
  if (drives.length && cold?.ok && rest?.ok) {
    const dI = Math.abs(cold.terminals[side].current - rest.terminals[side].current);
    const Rc = (plan.V !== 0 && dI > 1e-12 * area ? Math.min(Math.max((Math.abs(plan.V) * area) / dI, 1e-9), 1e6) : 1e6) / area;
    out.Rc = Rc;
    for (const [label, f, at] of drives) {
      attempt(`behind R ${label}`, () => {
        const Vs = at === 'ground' ? 0 : V0 + plan.V, R = f * Rc;
        const s = dev.solve({ V: { [side]: Vs }, R: { [side]: R } });
        const bad = judged(s);
        if (bad) return bad;
        const { V, current: I } = s.terminals[side];
        // (to 1e-9 of the volts: the terminal row is Ohm's law itself, so this reads the result's
        // bookkeeping, not the solve; the held twin below is the second route)
        const ohm = I * R - (Vs - V);
        if (Math.abs(ohm) > 1e-9 * Math.max(Math.abs(Vs), Math.abs(V), RT / FARADAY)) return `Ohm: I·R = ${I * R} V, V_s − V = ${Vs - V} V (R ${R.toExponential(2)} Ω·m²)`;
        const h = dev.solve({ V: { [side]: V } });
        if (!h.ok) return new Unsure(`held cold at its ${V} V: not ok, nothing to compare: ${first(h.detail ?? h.reason)}`);
        return sameTerminals(s, h, [`behind ${R.toExponential(2)} Ω·m²`, 'held at its V']);
      });
    }
  } else for (const [label] of drives) note(`behind R ${label}`, new Unsure('no cold solve at rest and at the bias to set its scale'));
  // 3b. Open circuit (a solar cell's V_oc), from cold.
  if (plan.openCircuit) attempt('open circuit', () => judged(dev.solve({ I: { [side]: 0 } })));
  // 3c. Driven by a current: a fraction of what passes at ±1 V (kinetics or transport can hold that to
  // nanoamps), found by a warm sweep; the current switched on from the rest state.
  if (plan.Ifrac !== undefined) {
    attempt('current-driven', () => {
      let s = dev.solve(at(V0));
      const V1 = Math.sign(plan.Ifrac);
      for (let j = 1; j <= 10; j++) {
        s = dev.solve({ from: s, ...at(V0 + (V1 * j) / 10) });
        if (!s.ok) return `no steady state at ${((V1 * j) / 10).toFixed(1)} V to find the limit: ${first(s.detail ?? s.reason)}`;
      }
      const target = Math.abs(plan.Ifrac) * s.terminals[side].current;
      const base = dev.solve(at(V0));
      if (!base.ok) return `not ok at rest: ${first(base.detail ?? base.reason)}`;
      const s1 = dev.solve({ from: base, I: { [side]: target } });
      const bad = judged(s1);
      if (bad) return bad;
      const I = s1.terminals[side].current;
      return Math.abs(I - target) <= 1e-6 * Math.abs(target) + 1e-12 * area ? '' : `drove ${target}, got ${I} A/m²`;
    });
  }
  // 3d. The back contact moved under a biased gate (a MOS capacitor's body bias), warm: where nothing
  // recombines, the carriers' levels must follow it through a bulk with ~1e3 minority carriers per
  // cm³. The same gate charge as the gate moved the other way, from cold.
  if (plan.back !== undefined) {
    attempt('back contact', () => {
      const g = dev.solve(at(plan.V));
      if (!g.ok) return `no steady state at the gate bias: ${first(g.detail ?? g.reason)}`;
      const s = dev.solve({ from: g, V: { left: plan.back } });
      const bad = judged(s);
      if (bad) return bad;
      const c = dev.solve({ V: { left: 0, [side]: plan.V - plan.back } });
      if (!c.ok) return `not ok cold at the gate bias less the back contact's: ${first(c.detail ?? c.reason)}`;
      const D = (x) => x.interfaces[plan.gate].displacement;
      return Math.abs(D(s) - D(c)) <= 1e-6 * plan.cap ? '' : `gate charge ${D(s)} with the back contact moved, ${D(c)} with the gate (C/m²)`;
    });
  }
  // 4. A step, then time: the conserved amounts at its end against its start (check's conservation).
  attempt('transient', () => {
    // With one passing terminal a voltage step is a gauge change. Let the written
    // concentrations react and diffuse from their initial state in that case.
    if (plan.relax) return judged(dev.advance({ by: plan.t, ...ADVANCE }));
    const s = dev.solve(at(V0));
    if (!s.ok) return `not ok at rest: ${first(s.detail ?? s.reason)}`;
    const a = dev.advance({ from: s, by: plan.t, ...at(V0 + plan.step), ...ADVANCE });
    if (!a.ok) return `failed: ${first(a.detail ?? a.reason)}`;
    return judged(a);
  });
  // 4b. A host run as a battery is, in a page's frames: charged at a current to a cutoff, held there, discharged, charged again a third of the way. What it holds is what
  // passed, to rounding; and let rest after each, its voltage is its own curve's at that filling (bench/curves.js reads it). (A level read wrongly stalls the run, or books lithium
  // that no current brought.)
  if (plan.cycle) {
    const { I, of, E, low, high, cMax } = plan.cycle, held = (s) => { const x = s.x, c = s.c.Li, w = dev.definition.geometry?.type === 'spherical' ? 3 : dev.definition.geometry ? 2 : 1; let t = 0; for (let j = 0; j < x.length; j++) { const l = j ? (x[j - 1] + x[j]) / 2 : 0, h = j < x.length - 1 ? (x[j] + x[j + 1]) / 2 : x[j]; t += (c[j] * (h ** w - l ** w)) / x.at(-1) ** w; } return t / cMax; };
    attempt('cycle', () => {
      let s = dev.solve({ I: { right: 0 } }), taken = 0, refused = 0;
      if (!s.ok) return `no open circuit: ${first(s.detail ?? s.reason)}`;
      const hour = of / I, top = Math.max(high, s.terminals.right.V + 0.01), bottom = Math.min(low, s.terminals.right.V - 0.01);
      const legs = [['charge', { I: { right: I }, until: { V: { right: { above: top } } } }, 1.2], ['hold', { V: { right: top }, until: { current: { right: { below: I / 20 } } } }, 1], ['discharge', { I: { right: -I }, until: { V: { right: { below: bottom } } } }, 1.2], ['charge again', { I: { right: I }, until: { V: { right: { above: top } } } }, 0.33]];
      for (const [leg, call, hours] of legs) {
        const x0 = held(s), t0 = s.time ?? 0; let passed = 0;
        for (let k = 0; k < 60; k++) {
          const a = dev.advance({ from: s, by: (hours * hour) / 60, promise: false, ...call, numerics: { maxAttempts: 2000 } });
          if (!a.ok) return `${leg}: refused ${((((s.time ?? 0) - t0) * 100) / (hours * hour)).toFixed(0)}% of the way, ${held(s).toFixed(3)} full: ${first(a.detail ?? a.reason)}`;
          passed += ((leg === 'hold' ? (a.terminals.right.current + s.terminals.right.current) / 2 : call.I.right) * (a.time - (s.time ?? 0))) / of; refused += a.diagnostics.rejected ?? 0; taken += a.diagnostics.accepted ?? 0; s = a;
          if (a.stopped) break;
        }
        const now = held(s);
        // (a held voltage's charge is summed here from its frames' ends alone: nothing to hold it to)
        if (leg !== 'hold' && Math.abs(x0 - now - passed) > 1e-9) return `${leg}: ${(x0 - now).toPrecision(10)} of the sites for the ${passed.toPrecision(10)} that passed`;
        const rest = dev.solve({ from: s, I: { right: 0 } });
        if (!rest.ok) return `${leg}: no rest after it: ${first(rest.detail ?? rest.reason)}`;
        const kept = held(rest), V = rest.terminals.right.V, far = Math.abs(V - E(kept));
        if (Math.abs(kept - now) > 1e-6) return `${leg}: ${now.toFixed(7)} full, and at rest ${kept.toFixed(7)}`;
        if (far > 1e-6) return `${leg}: rests at ${V.toFixed(6)} V, ${kept.toFixed(4)} full, where its curve has ${E(kept).toFixed(6)}`;
        if (!s.stopped && leg !== 'charge again' && leg !== 'hold') return `${leg}: no cutoff met in ${hours} of its capacity (${s.terminals.right.V.toFixed(4)} V, ${now.toFixed(4)} full)`;
      }
      // (a front as steep as a curve's cliff refuses one step in seven for its accuracy)
      return refused > 20 && refused > taken / 2 ? `${refused} steps refused for ${taken} taken` : '';
    });
  }
  // 5. The impedance about equilibrium: passive at every frequency, and (a MOS capacitor's) no more
  // capacitance than its oxide's. Its DC end against fresh solves is consistency's Y(0).
  if (plan.equilibrium) {
    attempt('impedance', () => {
      if (!rest?.ok) return 'no equilibrium to linearise about';
      const f = [1e-6, 1e-2, 1e2, 1e6, 1e9], Zr = dev.impedance({ from: rest, terminal: side, f });
      for (let j = 0; j < f.length; j++) {
        const p = Zr.points[j];
        if (!p.ok) return `refused at ${f[j]} Hz: ${first(p.detail ?? p.reason)}`;
        const re = Zr.Z.re[j], im = Zr.Z.im[j], m = Math.hypot(re, im);
        if (!Number.isFinite(m)) return `non-finite at ${f[j]} Hz`;
        // (to 1e-3 of |Z|: a nearly ideal capacitor's real part, 1e-7 of it, is resolved to ~1e-4)
        if (re < -1e-3 * m) return `not passive at ${f[j]} Hz: Re Z = ${re.toExponential(2)} of |Z| ${m.toExponential(2)}`;
        if (plan.cap && -1 / (2 * Math.PI * f[j] * im) > plan.cap * 1.001) return `C above C_ox at ${f[j]} Hz: ${(-1 / (2 * Math.PI * f[j] * im)).toExponential(3)} F/m² of ${plan.cap.toExponential(3)}`;
      }
      return '';
    });
  }
  return out;
}

// --- run (with --jobs J, a pool of J persistent child processes taking one case at a time in LPT
// order from bench/stress-weights.json, unknown cases weighed at the mean; merged in canonical order)
const names = onlyFamily ? [onlyFamily] : Object.keys(families);
if (onlyFamily && !families[onlyFamily]) throw new Error(`no family '${onlyFamily}' (known: ${Object.keys(families).join(', ')})`);
const jobs = Math.max(1, +flag('jobs', 1)), child = flag('cases'), worker = argv.includes('--worker');
const results = [];
const t0 = performance.now();
if (worker) {
  const { createInterface } = await import('node:readline');
  for await (const line of createInterface({ input: process.stdin, crlfDelay: Infinity })) {
    if (!line) continue;
    const { idx, family, k } = JSON.parse(line);
    process.stdout.write(`${JSON.stringify({ idx, res: runCase(family, k) })}\n`);
  }
  process.exit(0);
}
if (child) {
  const [a, b] = child.split(':').map(Number);
  for (let k = a; k < b; k++) results.push(runCase(onlyFamily, k));
  process.stdout.write(JSON.stringify(results));
  process.exit(0);
}
if (jobs > 1 && onlyCase === undefined) {
  const { spawn } = await import('node:child_process');
  const { createInterface } = await import('node:readline');
  let weights = {};
  try { weights = JSON.parse(readFileSync(new URL('./stress-weights.json', import.meta.url), 'utf8')); } catch {}
  const vals = Object.values(weights).filter((v) => Number.isFinite(v) && v > 0);
  const mean = vals.length ? vals.reduce((a, b) => a + b, 0) / vals.length : 1;
  const tasks = [];
  for (const family of names) {
    for (let k = FROM; k < FROM + nOf(family); k++) {
      const w = weights[`${family} ${k}`];
      tasks.push({ idx: tasks.length, family, k, w: Number.isFinite(w) && w > 0 ? w : mean });
    }
  }
  const queue = [...tasks].sort((a, b) => b.w - a.w || a.idx - b.idx);
  const outs = new Array(tasks.length);
  let next = 0;
  const runWorker = () => new Promise((done, fail) => {
    const p = spawn(process.execPath, [new URL(import.meta.url).pathname, '--worker'], { stdio: ['pipe', 'pipe', 'inherit'] });
    const rl = createInterface({ input: p.stdout, crlfDelay: Infinity });
    let pending = null, failed = false;
    const dispatch = () => {
      if (next >= queue.length) { pending = null; p.stdin.end(); return; }
      pending = queue[next++];
      p.stdin.write(`${JSON.stringify({ idx: pending.idx, family: pending.family, k: pending.k })}\n`);
    };
    rl.on('line', (line) => {
      if (!line || failed) return;
      const { idx, res } = JSON.parse(line);
      outs[idx] = res;
      dispatch();
    });
    p.on('error', (err) => { failed = true; fail(err); });
    p.on('close', (code) => {
      if (failed) return;
      if (code !== 0 || pending !== null) fail(new Error(`worker exited ${code}${pending ? ` on ${pending.family} ${pending.k}` : ''}`));
      else done();
    });
    dispatch();
  });
  await Promise.all(Array.from({ length: Math.min(jobs, tasks.length) }, runWorker));
  for (const o of outs) results.push(o);
} else {
  for (const family of names) {
    const ks = onlyCase === undefined ? Array.from({ length: nOf(family) }, (_, k) => FROM + k) : [onlyCase];
    for (const k of ks) {
      const res = runCase(family, k);
      results.push(res);
      if (onlyCase !== undefined) console.log(JSON.stringify(res, null, 1));
    }
  }
}
const tally = {}, failures = [], unsure = [];
for (const { family, k, scenarios } of results) {
  for (const [s, v] of Object.entries(scenarios)) {
    const key = `${family}: ${s}`;
    tally[key] ??= { ok: 0, of: 0, unsure: 0 };
    tally[key].of++;
    if (v === 'ok') tally[key].ok++;
    else if (v?.unsure !== undefined) tally[key].ok++, tally[key].unsure++, unsure.push(`${family} ${k} · ${s}: ${v.unsure}`);
    else failures.push(`${family} ${k} · ${s}: ${v}`);
  }
}
const ms = performance.now() - t0;
const width = Math.max(...Object.keys(tally).map((s) => s.length));
for (const [key, { ok, of, unsure: u }] of Object.entries(tally)) console.log(`${key.padEnd(width)}  ${String(ok).padStart(4)} / ${of}${u ? `  (${u} unsure)` : ''}`);
const total = Object.values(tally).reduce((t, v) => ({ ok: t.ok + v.ok, of: t.of + v.of }), { ok: 0, of: 0 });
console.log(`\n${total.ok} of ${total.of} passed (${((100 * total.ok) / total.of).toFixed(1)}%), ${unsure.length} of them unsure, ${(ms / 1000).toFixed(1)} s`);
if (showUnsure && unsure.length) console.log(`\nUnsure (passed, a check skipped or undecided):\n  ${unsure.join('\n  ')}`);
// a scenario a hundred times as long as its family's do (and over two seconds): a crawl is a find too
const slow = [];
for (const family of names) {
  const of = results.filter((q) => q.family === family);
  for (const s of new Set(of.flatMap((q) => Object.keys(q.ms ?? {})))) { const t = of.map((q) => q.ms[s]).filter((v) => v !== undefined).sort((a, b) => a - b), mid = Math.max(t[t.length >> 1], 1); for (const q of of) if (q.ms[s] > 100 * mid && q.ms[s] > 2000) slow.push(`${family} ${q.k} · ${s}: ${(q.ms[s] / 1000).toFixed(1)} s, its family's ${(mid / 1000).toFixed(3)}`); }
}
if (slow.length) console.log(`\nSlow (a hundred times their families' median):\n  ${slow.join('\n  ')}`);
if (failures.length) console.log(`\nFailures (rerun one with: npm run stress -- <family> <case>):\n  ${failures.join('\n  ')}`);
// A family none of whose cases builds judges nothing, and a summary that keeps its builds as known
// failures hides that (react built 0 of 40 for its first days, on a renamed option): refused on a
// whole run under --check and --save alike, as is a summary that holds such a family
// (a build is tallied only where it threw, so a family is unbuilt where its build failures are its n cases)
const unbuilt = (t, n) => Object.entries(t).filter(([key, v]) => key.endsWith(': build') && v.of - v.ok >= (n ?? nOf(key.slice(0, -': build'.length)))).map(([key]) => `${key.slice(0, -': build'.length)} (0 of ${n ?? v.of})`);
const dead = onlyCase === undefined && (checking || save) ? [...unbuilt(tally), ...(checking ? unbuilt(saved.tally ?? {}).map((d) => `${d} in the summary`) : [])] : [];
if (dead.length) {
  console.log(`\nFamilies that build none of their cases, so nothing in them is judged: ${dead.join('; ')}`);
  process.exitCode = 1;
}
if (checking) {
  // A failure is known by its case and scenario (its message carries numbers that may move). A
  // consistency scenario's name has a colon of its own ('consistency: modes'): cut at the one after it,
  // so a known failure of one group can't hide a new failure of another (cut at the first, semi 38's
  // known decay check, 'consistency: modes', keyed 'semi 38 · consistency' and covered Y(0) and amounts)
  const key = (f) => {
    const at = f.indexOf(' · ') + 3, colon = f.indexOf(': ', at);
    return f.slice(0, f.startsWith('consistency: ', at) ? f.indexOf(': ', colon + 2) : colon);
  };
  const known = new Set(saved.failures.map(key)), now = new Set(failures.map(key));
  const ran = (f) => { const [fam, k] = f.split(' '); return names.includes(fam) && (onlyCase === undefined ? +k < nOf(fam) : +k === onlyCase); };
  const fresh = failures.filter((f) => !known.has(key(f))), fixed = saved.failures.filter((f) => ran(f) && !now.has(key(f)));
  if (fixed.length) console.log(`\nPassing now, failing in bench/stress.json (save the summary): ${fixed.map(key).join('; ')}`);
  if (fresh.length) {
    console.log(`\nNew failures against bench/stress.json:\n  ${fresh.join('\n  ')}`);
    process.exitCode = 1;
  } else console.log("\nNo failures beyond bench/stress.json's.");
}
if (save && dead.length) console.log('Not saved: a family above builds none of its cases.');
else if (save) {
  writeFileSync(new URL('./stress.json', import.meta.url), JSON.stringify({ n: N, wider: W, tally, failures }, null, 2) + '\n');
  console.log('Saved bench/stress.json');
}
