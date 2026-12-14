// The grid's error in words and numbers a page can use: grid-error.js's estimate, each reading beside its value
// and the scale it is judged on, for a solve's warning (api.js) and for check(r) (check.js).
//
// CONTRACT
//
// gridReadings(model, state, estimate) → [{ key, kind, name, value, error, scale, relative, unit }], one per reading of
// the estimate (gridError's, ok: true). error is the grid's value less the continuum's, signed, in the reading's
// unit; relative, error over scale (or over the corrected reading, if larger), NaN where the reading is round-off. The scales are check()'s: a species' own
// ledger for what a terminal supplies of it (the largest of its supplies and reactions), the least of its species'
// ledgers for a reaction or a light, the largest current a ledger carries for a current (with more than two terminals,
// among those supplying that terminal, if any), the span of the
// terminals' voltages (at least RT/F) for a voltage, and its own size for a charge, above a thousandth of the
// device's largest. A ledger whose terms are round-off of what its channels carry one way has none.
// trustOf(estimate) → 'about', 'at least' or 'none': what its numbers are worth. Where a region's end cells are the
// expansion's, by the larger of the two sizes it goes in there (grid-error.js bow): how far the charge bends φ, and
// the cell's length over its Debye length. Under WORTH.about they are the error; to WORTH.least they fall short of it
// (a reading left over from two parts' opposite errors can even change sign); past that they mean nothing. Where the
// end cells were solved again (layers) that says nothing of them, and the numbers are the error as long as the charge
// in the cells beside them bends φ by under WORTH.least. And nothing, where the linear part's correction is past 1 RT.
// gridWarning(model, state, estimate, definition) → { code: 'grid.error', … } or null: a flow (a current, a
// supply, a reaction's total) or a voltage off by more than FLOW_ERROR of its scale, or, where the estimate is
// worth no number, put over UNSURE off by it, in words alone (over FLOW_ERROR still where a correction between 1 and 3 RT is all that takes the number:
// a transistor's, a diode's in reverse, its sign and half its size hold there, and a warning that stopped as the error grew past it would mislead). A charge speaks at a blocking contact, which has
// nothing else to read in a steady state, where it is off by that share of the largest any terminal holds too. Elsewhere it doesn't: on a grid that has every current right a region's
// can be 3% off, and no page reads it. (With layers: the hmin their regions need, in regrid and in words. With more than two terminals, refine elsewhere too.)
// gridVerdict(…the same) → { warning, flows, charges, reacting }: gridWarning's, and what the estimate has judged well enough to overrule a
// rule of thumb about the same grid (conditions.js grid.debye, grid.drift): flows, that every current, voltage, supply and
// reaction is within FLOW_ERROR but for what warning says; charges, that every charge is too. reacting([from, to]) → the largest
// share of a species' ledger that a bulk reaction passes at those nodes: what peaks inside a layer on few cells is where the estimate
// misses most (a depletion layer's recombination), and says 'about' all the same.
// peakOf(estimate, readings) → the reaction the grid can't follow, { key, name, share, node }, or null: one whose boxes' corrections are over PEAKED.unsized
// of its species' ledger where the estimate puts a flow off by FLOW_ERROR, or over PEAKED.coarse whatever it puts: recombination peaking on a few cells of a
// depletion layer. Its numbers are then no size, often no sign (trustOf: 'none'), and what is said is in words alone (docs/internals.md, "A reaction's
// peak on few cells"). Between the two bars, with nothing put off by that much, a page hears nothing: a diode in reverse is there, its current right. What a port
// spreads counts the same way past PEAKED.port, only where a flow is put off (a cable on cells as long as its length constant).
// said(reading, trust) → its error in a sentence's words ('560 times too large', of either sign, where it is most of the reading); unsaid(model, estimate) → why there is no number, where
// trust is 'none'. They read the state and write nothing.
import { FARADAY } from './constants.js';
import { evaluateState, workspace } from './assemble.js';
import { solutionParts } from './readout.js';
import { DEFAULTS, cutCells, defaultSpacing, finerGrid, gridGiven } from './grid.js';
import { wording } from './names.js';
import { spots } from './plain-words.js';

export const WORTH = Object.freeze({ about: 1, least: 3 }), FLOW_ERROR = 1e-2, UNSURE = 5e-2, PEAKED = Object.freeze({ unsized: 2e-2, coarse: 1e-1, port: 1.5e-1 });
// (the error a suggested grid aims at, half the bar, the estimate reading low as a wall's cells lengthen; and the
// finest one it suggests in one go)
const AIM = 5e-3, FINEST = 8;
// (and where a layer lies inside a cell: its wall's cell in its own Debye lengths, and the growth from there)
const IN_LAYER = 0.1, GROWTH = 1.2;
const FLOWS = new Set(['current', 'voltage', 'supply', 'reaction']);

export function trustOf({ bow, largest }, peak = null) {
  const size = Math.max(bow.end, bow.debye);
  return peak || !(size < WORTH.least) || !((bow.past ?? 0) < WORTH.least) || !(largest < 1) ? 'none' : size < WORTH.about ? 'about' : 'at least';
}

export function peakOf({ peaks = [] }, readings) {
  const off = readings.some((r) => FLOWS.has(r.kind) && Math.abs(r.relative) > FLOW_ERROR), bar = off ? PEAKED.unsized : PEAKED.coarse;
  const all = peaks.map((p) => { const r = readings.find((q) => q.key === p.key); return { ...p, name: r?.name, share: p.share * Math.abs(r?.value / r?.scale) }; }).filter((p) => (p.port === undefined ? p.share > bar : off && p.share > PEAKED.port));
  return all.length ? all.reduce((a, b) => (b.share > a.share ? b : a)) : null;
}

// Each species' ledger over the whole device: its terms by process, the largest (size), and whether they are
// more than round-off: above 1e-10 of what its channels carry one way, or smaller and closed.
const carriers = new WeakMap();
function ledgers(model, state, ws) {
  const { layout: L, spec } = model, n = L.n;
  let all = carriers.get(L); // (each species' channels, their processes and their ends' species: found once a layout)
  if (!all) carriers.set(L, (all = L.channels.filter((c) => c.carries === 'species').map((c) => ({ index: c.index, slot: c.slot, from: c.offset, to: c.offset + c.inputs.length, what: processOf(c), ends: c.ends.map(({ row, nu }) => [row < n ? L.species[row] : L.readbacks[row - n].species, nu]) }))));
  const { slopes } = ws, out = spec.species.map(() => ({ terms: new Map(), gross: 0 }));
  const add = (i, what, v) => { if (out[i]) out[i].terms.set(what, (out[i].terms.get(what) ?? 0) + v); };
  for (const { index, slot, from, to, what, ends } of all) {
    const rate = slot >= 0 ? state.u[slot] + state.uLo[slot] : ws.rate[index];
    let gross = Math.abs(rate);
    for (let k = from; k < to; k++) gross = Math.max(gross, Math.abs(slopes[k]));
    for (const [i, nu] of ends) {
      if (!out[i]) continue;
      out[i].gross += Math.abs(nu) * gross;
      if (what !== null) add(i, what, nu * rate);
    }
  }
  for (const rb of L.readbacks) if (rb.kind === 'supply') add(rb.species, `supply ${rb.terminal}`, ws.R[rb.index - n]);
  for (const l of out) {
    const terms = [...l.terms.values()];
    l.size = terms.reduce((m, v) => Math.max(m, Math.abs(v)), 0);
    l.real = l.size > 1e-10 * l.gross || (l.size > 1e-22 * l.gross && Math.abs(terms.reduce((s, v) => s + v, 0)) <= 1e-6 * l.size);
  }
  return out;
}
// a channel's process, by grid-error.js's keys; null for what moves a species along x or across a face
function processOf(c) {
  let m;
  if ((m = /^rx(\d+)@/.exec(c.id))) return `bulk ${m[1]}`;
  if ((m = /^bv(\d+)@(\d+)$/.exec(c.id))) return `face ${m[2]}:${m[1]}`;
  if ((m = /^light@(.*):\d+$/.exec(c.id))) return `light ${m[1]}`;
  return /^(contact|port):/.test(c.record) ? c.record : null;
}

const owner = (name) => (name === 'left' || name === 'right' ? `the ${name} contact` : `port '${name}'`);

export function gridReadings(model, state, estimate) {
  const { spec, layout: L } = model, ws = evaluateState(model, state.u, state.uLo, state.driveSample ?? model.driveSample(state.controls ?? {}), workspace(model));
  const read = solutionParts(model, state), books = ledgers(model, state, ws), words = wording(spec);
  const real = (i) => (books[i]?.real ? books[i].size : NaN);
  // Two terminals read the same current. With more, a port's carriers can be a small share of the device's.
  const carried = (supply) => spec.species.reduce((m, s, i) => {
    if (!s.z || !books[i].real || (supply && !Object.hasOwn(supply, s.name))) return m;
    return Math.max(m, FARADAY * Math.abs(s.z) * books[i].size);
  }, 0);
  const through = carried();
  const volts = Object.values(read.terminals).map((t) => t.V).filter(Number.isFinite), span = volts.reduce((m, v) => Math.max(m, v), -Infinity) - volts.reduce((m, v) => Math.min(m, v), Infinity);
  // the charge each record stores, and the floor a charge is read above
  const stored = new Map();
  let content = 0;
  for (const st of L.stores) if ((st.gauss >= 0 || st.terminal >= 0) && st.charge) {
    const q = FARADAY * st.charge * ws.amount[st.index];
    stored.set(st.record, (stored.get(st.record) ?? 0) + q);
    content += Math.abs(q);
  }
  const largest = [...stored.values()].reduce((m, q) => Math.max(m, Math.abs(q)), 0), floor = Math.max(1e-3 * largest, 1e-9 * content);
  const least = (key) => { const of = books.filter((b) => b.real && b.terms.has(key)).map((b) => b.size); return of.length ? of.reduce((a, b) => Math.min(a, b)) : NaN; };
  const place = (record) => { const m = /^(region|face):(\d+)$/.exec(record); return m ? words[m[1]](+m[2]) : owner(record.replace(/^\w+:/, '')); };
  return [...estimate.readings].map(([key, { kind, error, unit }]) => {
    let m, value, name, scale;
    if ((m = /^(.*) current$/.exec(key))) {
      const t = m[1], size = model.terminals.length > 2 ? carried(read.terminals[t].supply) || through : through;
      value = read.terminals[t].current; name = t === 'left' || t === 'right' ? `${owner(t)}'s current` : `the current at ${owner(t)}`;
      scale = size > 0 ? Math.max(size, Math.abs(value)) : NaN;
    } else if ((m = /^(.*) V$/.exec(key))) { value = read.terminals[m[1]].V; name = `${owner(m[1])}'s voltage`; scale = Math.max(model.VT, span); }
    else if ((m = /^(.*) charge$/.exec(key))) { value = read.terminals[m[1]].charge; name = `${owner(m[1])}'s charge`; scale = Math.abs(value) > floor ? Math.abs(value) : NaN; }
    else if ((m = /^(.*) supply (.*)$/.exec(key))) { value = read.terminals[m[1]].supply[m[2]]; name = `${owner(m[1])}'s supply of ${m[2]}`; scale = real(spec.species.findIndex((s) => s.name === m[2])); }
    else if ((m = /^bulk (\d+)$/.exec(key))) { const r = read.bulkReactions[+m[1]]; value = r.total; name = `the total of ${r.equation ?? r.path}`; scale = least(key); }
    else if ((m = /^face (\d+):(\d+)$/.exec(key))) { const r = read.faceReactions.find((q) => q.face === +m[1] && q.reaction === +m[2]); value = r.total; name = `the total of ${r.equation ?? `reaction ${m[2]}`} at ${words.face(+m[1])}`; scale = least(key); }
    else if ((m = /^light (.*)$/.exec(key))) { value = read.light[m[1]].total; name = `the total of light '${m[1]}'`; scale = least(key); }
    else { const record = key.replace(/ stored$/, ''); value = stored.get(record) ?? 0; name = `the charge ${/^(region|face):/.test(record) ? `in ${place(record)}` : `on ${place(record)}`}`; scale = Math.abs(value) > floor ? Math.abs(value) : NaN; }
    return { key, kind, name, value, error, scale, relative: error / Math.max(scale, Math.abs(value - error)), unit };
  });
}

// The size of a reading's error as a person would say it: a share of the reading itself, corrected; in its own
// units where it is small beside its scale (a cell near open circuit) or a voltage, whose zero is a choice.
// Why an estimate is worth no number: a layer of charge inside the end cell, or a level its correction moves by over
// 1 RT, a species that runs nearly out within a cell (a reaction's or a limiting current's thin layer).
export function unsaid({ spec }, { bow, node: worst }, peak = null) {
  if (peak) return { node: peak.node, words: `the cells at ${wording(spec).at(peak.node)} are too long for ${peak.port === undefined ? `a peak there in what ${peak.name.replace(/^the total of /, '')} does` : `how fast what port '${peak.port}' passes changes there`}` };
  const { at } = wording(spec), layer = !(Math.max(bow.end, bow.debye, bow.past ?? 0) < WORTH.least), node = layer ? bow.node : worst;
  return { node, words: `the cells${node >= 0 ? ` at ${at(node)}` : ''} are too long for ${layer ? 'the layer of charge there' : 'a concentration that falls away within one of them'}` };
}

const upper = (s) => s.replace(/^./, (c) => c.toUpperCase());
const round = (v, digits, down) => { const [m, e] = v.toExponential(down ? 12 : digits - 1).split('e'); return Number(`${down ? Math.trunc(+m) : m}e${e}`); };
export function said({ kind, value, error, scale, unit }, trust) {
  const atLeast = trust === 'at least', size = (v) => `${trust} ${round(Math.abs(v), 2, atLeast)}`, true_ = value - error;
  if (kind === 'voltage') return `${Math.abs(error) < 0.1 ? `${size(1e3 * error)} mV` : `${size(error)} V`} too ${error > 0 ? 'high' : 'low'}`;
  const times = value / true_;
  if (Math.abs(value) >= scale && (times > 2 || (times > 0 && times < 0.5))) return `${size(Math.max(times, 1 / times))} times too ${times > 1 ? 'large' : 'small'}`;
  if (Math.abs(true_) > 0.5 * scale && true_ * value > 0) return `${size((100 * error) / true_)}% too ${error * value > 0 ? 'large' : 'small'}`;
  return `${size(error)} ${unit} too ${error > 0 ? 'high' : 'low'}`;
}

// How to cut every cell f-fold, in the terms the definition gave its grid in
// (plain: in a reader's words, without the regrid)
function advice(def, f, plain) {
  const own = def.regions.filter((r) => gridGiven(r.grid)).length, m = (v) => Number((v / f).toPrecision(2)).toExponential(), ratio = (r = DEFAULTS.ratio) => Number((1 + (r - 1) / f).toPrecision(3));
  const regrid = plain ? '' : 'dev.regrid(warning.regrid), or ';
  // (the cells' growth cut with them: from finer walls at the same ratio, a steep profile a little way in meets cells as long as before)
  if (own) return `${regrid}each hmin and hmax in the definition divided by ${f}, with ratio: ${def.regions.reduce((least, r) => Math.min(least, ratio(r.grid?.ratio ?? def.grid?.ratio)), Infinity)}`;
  if (gridGiven(def.grid)) return `${regrid}grid: { ${[...['hmin', 'hmax', 'hLeft', 'hRight'].filter((k) => def.grid[k] !== undefined).map((k) => `${k}: ${m(def.grid[k])}`), ...(def.grid.minCells !== undefined ? [`minCells: ${f * def.grid.minCells}`] : []), `ratio: ${ratio(def.grid.ratio)}`].join(', ')} }`;
  const d = defaultSpacing(1), by = (v) => Math.round(f / v);
  return `${regrid}in each region grid: { hmin: length/${by(d.hmin)}, hmax: length/${by(d.hmax)}, ratio: ${ratio()} }${plain ? '' : ` (no grid was given, and the default is hmin: length/${by(d.hmin) / f}, hmax: length/${by(d.hmax) / f})`}`;
}

// The grid a layer inside a cell needs: its region's own options, from hmin at the walls.
export function layeredGrid(def, spec, layers) {
  const regions = {}, own = finerGrid(def, spec, 1), num = (v) => Number(v.toPrecision(2));
  for (const { region, debye } of layers) {
    const { name } = def.regions[region], { hmin, hmax, ratio, minCells } = own[name];
    regions[name] = { hmin: Math.min(num(IN_LAYER * debye), hmin ?? Infinity), ...(hmax !== undefined && { hmax }), ratio: Math.min(GROWTH, num(ratio)), minCells };
  }
  return { regions, words: Object.entries(regions).map(([name, { hmin, hmax, ratio }]) => `in region '${name}' grid: { hmin: ${hmin.toExponential()}${hmax === undefined ? '' : `, hmax: ${num(hmax).toExponential()}`}, ratio: ${ratio} }`).join(' and ') };
}

export const gridWarning = (model, state, estimate, definition) => gridVerdict(model, state, estimate, definition).warning;
export function gridVerdict(model, state, estimate, definition) {
  if (!estimate?.ok) return { warning: estimate?.jump?.share > FLOW_ERROR ? jumpOf(model, estimate.jump, definition) : null, flows: false, charges: false, reacting: () => Infinity };
  const all = gridReadings(model, state, estimate), peak = peakOf(estimate, all), trust = trustOf(estimate, peak), near = estimate.largest < WORTH.least && trustOf({ ...estimate, largest: 0 }) !== 'none', bar = trust === 'none' && !peak && !near ? UNSURE : FLOW_ERROR;
  // (a contact that passes nothing has its charge to read, on the scale of the largest a terminal holds: one near its zero of charge
  // is 100% off itself and no matter)
  const held = all.reduce((m, r) => (r.kind === 'charge' ? Math.max(m, Math.abs(r.value)) : m), 0), size = (r) => (r.kind === 'charge' ? Math.abs(r.error) / held : Math.abs(r.relative));
  const blocks = (name) => !all.some((r) => r.key.startsWith(`${name} supply `)), read = (r) => FLOWS.has(r.kind) || (r.kind === 'charge' && blocks(r.key.replace(/ charge$/, '')));
  const off = all.filter((r) => read(r) && Number.isFinite(r.relative) && Math.min(size(r), Math.abs(r.relative)) > bar);
  const flows = trust === 'about', charges = flows && all.every((r) => r.kind !== 'charge' || !(Math.abs(r.relative) > bar));
  const reacting = ([from, to]) => {
    const { bulkReactions } = solutionParts(model, state), { vol } = model.spec.grid;
    let most = 0;
    for (const r of all) {
      const k = /^bulk (\d+)$/.exec(r.key);
      if (!k || !Number.isFinite(r.relative)) continue;
      const { rate } = bulkReactions[+k[1]];
      let here = 0;
      for (let g = from; g <= to; g++) if (rate[g]) here += Math.abs(rate[g]) * vol[g];
      most = Math.max(most, here / r.scale);
    }
    return most;
  };
  if (peak && peak.port === undefined && peak.share > PEAKED.coarse) { off.length = 0; off.push({ ...all.find((r) => r.key === peak.key), relative: peak.share }); }
  return { warning: off.length ? warningOf(model, estimate, definition, { trust, off, size, peak }) : null, flows, charges, reacting };
}
// Where a gate stops along a channel, on cells that miss a share of the drive there (grid-error.js crossed): the resistance changes at once, and cells take it as a slope.
function jumpOf(model, { node, share }, definition) {
  const { grid, regions } = model.spec, at = wording(model.spec).at(node), { name } = regions[grid.nodeRegion[node]], { words, regrid } = cutCells(definition, model.spec, node, Math.max(grid.segLength[node - 1], grid.segLength[node]) / Math.min(2 * FINEST, Math.max(2, share / AIM)));
  return { code: 'grid.error', where: at, trust: 'none', node, severity: share, regrid,
    message: `The current along region '${name}' may be well off, by how much this can't say: the grid it was calculated on is too coarse at ${spots(at)}, where a gate stops.`, fix: `${words}, and again until this goes.`,
    detail: `this grid is too coarse where a gate stops, at ${at}: the resistance changes there at once, and the cells there miss about ${Number((100 * share).toPrecision(1))}% of what drives the current. ${words}, and see that check(r) passes` };
}
function warningOf(model, estimate, definition, { trust, off, size, peak = null }) {
  // (the first of those within a thousandth of the worst: one current read at two ends, or a supply and the current it is, name one end as a slider moves)
  const how = (r) => Math.min(size(r), Math.abs(r.relative)), most = off.reduce((m, r) => Math.max(m, how(r)), 0), worst = off.find((r) => how(r) >= 0.999 * most), { layers = [] } = estimate;
  const where = worst.name, more = off.length - 1, severity = Math.abs(worst.relative);
  if (trust === 'none') {
    const { node, words } = unsaid(model, estimate, peak), { grid } = model.spec, cell = node < 0 ? NaN : Math.max(grid.regionStart[grid.nodeRegion[node]] < node ? grid.segLength[node - 1] : 0, grid.regionEnd[grid.nodeRegion[node]] > node ? grid.segLength[node] : 0), cut = node < 0 ? null : cutCells(definition, model.spec, node, cell / 4);
    return { code: 'grid.error', where, reading: worst.key, trust, node, severity,
      message: `${upper(worst.name)} may be well off, by how much this can't say: the grid it was calculated on is too coarse${node < 0 ? '' : ` at ${spots(wording(model.spec).at(node))}`}.`,
      regrid: cut?.regrid ?? { regions: finerGrid(definition, model.spec, 4) }, fix: `${cut?.words ?? 'Divide every hmin, hmax and ratio - 1 by 4'}, and again until this goes or says how far off it is.`,
      detail: `this grid is too coarse for the answer: ${words}, so ${worst.name} may be well off, by an amount that can't be estimated on this grid. Give that region a finer hmin (a quarter of this one to start with), and see that check(r) passes` };
  }
  const short = (at = '') => `${upper(worst.name)} reads ${said(worst, trust)}${more ? `, and ${more} more reading${more > 1 ? 's are' : ' is'} off too` : ''}: the grid this was calculated on is too coarse${at}.`;
  const lead = `this grid is too coarse for the answer: it makes ${worst.name} ${said(worst, trust)}${more ? ` (and ${more} more reading${more > 1 ? 's' : ''} off by over ${100 * FLOW_ERROR}%)` : ''}`;
  const found = { code: 'grid.error', where, reading: worst.key, value: worst.value, error: worst.error, relative: worst.relative, unit: worst.unit, trust, severity };
  const asked = Math.max(2, Math.ceil(Math.sqrt(severity / AIM))), finer = Math.min(asked, FINEST);
  if (layers.length) {
    // Independent currents can miss in different regions. A layer in the emitter says nothing about the base.
    const layer = layeredGrid(definition, model.spec, layers), { node } = layers[0], elsewhere = model.terminals.length > 2;
    const regions = elsewhere ? { ...finerGrid(definition, model.spec, finer), ...layer.regions } : layer.regions;
    const words = layer.words + (elsewhere ? `, and cells ${finer} times shorter in the other regions` : '');
    return { ...found, node, regrid: { regions }, message: short(elsewhere ? '' : ` at ${spots(wording(model.spec).at(node))}`), fix: `Use dev.regrid(warning.regrid), or ${words}.`,
      detail: `${lead}. A layer of charge lies inside ${layers.length > 1 ? 'one cell in each of ' + layers.length + ' regions, one' : 'the cell'} at ${wording(model.spec).at(node)}: give it cells of its own, dev.regrid(warning.regrid), or ${words}` };
  }
  return { ...found, finer, regrid: { regions: finerGrid(definition, model.spec, finer) },
    message: short(),
    fix: `Cells ${finer} times shorter ${finer < asked ? 'come closer' : `should bring that under ${100 * FLOW_ERROR}%`}: dev.regrid(warning.regrid), or ${advice(definition, finer, true)}.`,
    detail: `${lead}. ${finer < asked ? `Try cells ${finer} times shorter and solve again` : `Cells ${finer} times shorter should bring that under ${100 * FLOW_ERROR}%`}: ${advice(definition, finer)}` };
}
