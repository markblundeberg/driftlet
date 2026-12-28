// A refusal's three texts: reason, which a page shows a learner who can't check it; fix, for the page's author; and detail,
// for whoever looks into it.
//
// CONTRACT
//
// plainly(verb, raw, model, def) → { code, reason, fix } for a refusal of src's (raw, ok: false, its reason in the solver's
// words, its fault the facts behind it, by index), or of a stability() whose reason says what it left open. The facade
// (api.js) puts the solver's words whole in detail. reason: one or two plain sentences: what the device can't do, or
// what driftlet couldn't find, where, and the number that matters with its unit, in no code. fix: what the page's author
// can write to change that. code: a stable name for the kind, below. Nothing here reads raw.reason to learn what happened: a fault is
// set where the fact is known (steady.js, advance.js, conditions.js, …).
//
// What a reason may claim. A cause is named only where the state shows it and a second route agrees (limit.depleted:
// advance.js heldFault, steady.js's ramp). Where the solver only failed, the reason says driftlet couldn't find the
// answer, not that there is none.
//
//   limit.depleted     a current used up a species where it takes it (with the current the steady ramp reached, or the one at an
//                      analytic layer whose salt has gone)
//   limit.saturated    a held current past what electrons and holes supply, however hard it is pulled: a lit cell past its photocurrent
//   limit.full         a held current filled, or emptied, a lattice's surface faster than it spreads
//   steady.charging    the held current charges what has no way out: no steady state
//   steady.filling     a light makes, or uses up, what nothing takes back: no steady state
//   solve.not-found    no steady state found, how far the ramp got
//   solve.unverified   Newton converged, and the flows don't balance: not returned
//   solve.slow         a part only very slow flows feed (a reaction, a barrier), and Newton didn't find where it ends
//   solve.start        a cold start that can't be made
//   solve.budget       budgetMs spent first (done: false)
//   advance.start, advance.jump   the cold start, or a jump in a drive, not taken in one solve
//   advance.stopped    the steps stop converging at a time, the cause not known
//   advance.drifted    the steps reached the end, their carried rounding past its allowance
//   advance.runaway    the same as stopped, with the held terminal's voltage running away and no steady state found
//   advance.steps      numerics.maxAttempts spent, its steps passing
//   advance.clock      the clock reads too late for a time this short
//   advance.accuracy   a reading's error over what rtol asks, its reruns spent
//   grid.layer, layer.drop, layer.reach, layer.curved, statistics.fold   a state the model's own forms don't reach (conditions.js)
//   impedance.no-dc, impedance.not-found, stability.undecided, stability.modes, stability.counted, stability.failed
//   branch.start, branch.stopped, branch.steps, branch.mismatch, from.unsteady, carry.not-found, drive.unsupported
//   call.refused       the call itself, a mistake in the page's code: in its own words, which are the author's, in all three
import { wording } from './names.js';
import { fig, figLength, figTime, figVolts, spots } from './plain-words.js';
import { DEFAULTS, defaultSpacing, unsized } from './grid.js';

const NAMES = { 'e-': 'electrons', 'h+': 'holes' };
const list = (xs) => (xs.length > 1 ? `${xs.slice(0, -1).join(', ')} and ${xs.at(-1)}` : xs[0]);
const key = (name) => (/^[A-Za-z_$][\w$]*$/.test(name) ? name : `'${name}'`);
// a number a page can give as it stands, a little inside x: to digits, rounded toward zero
const within = (x, share, digits = 2) => {
  const y = Math.abs(x) * share, unit = Number(`1e${Math.floor(Math.log10(y)) + 1 - digits}`);
  return Math.sign(x) * Number((Math.floor(y / unit * (1 + 1e-12)) * unit).toPrecision(digits));
};

export function plainly(verb, raw, model, def) {
  const fault = raw.fault, say = fault && SAYS[fault.kind];
  if (!say) return { code: 'call.refused', reason: raw.reason, fix: raw.reason };
  const { spec } = model, w = wording(spec), amps = spec.geometry && spec.geometry.type !== 'planar' ? 'A' : 'A/m²';
  const c = {
    verb, raw, spec, def, w, amps,
    names: (is) => list([...new Set(is.map((i) => NAMES[w.sp(i)] ?? w.sp(i)))]),
    // (a place in a region, near an end where it is within a twentieth of the region's length of it)
    at: (f) => {
      if (f.where) return `at ${f.where}`;
      const g = f.node ?? f.box, { grid, regions } = spec, r = grid.nodeRegion[g], x = grid.x[g], lo = grid.regionStart[r], hi = grid.regionEnd[r], close = 0.05 * regions[r].length;
      for (const [end, name] of [[lo, 'left'], [hi, 'right']]) if (g !== end && Math.abs(x - grid.x[end]) <= close) return `near the ${name} end of ${w.region(r)}`;
      return `at ${spots(w.at(g))}`;
    },
    current: (x) => `${fig(x, 3)} ${amps}`,
    region: (g) => w.region(spec.grid.nodeRegion[g]),
  };
  return say(fault, c);
}

// (a run that stopped within a millionth of its time never started)
const started = (f) => f.time > 0 && !(f.went < 1e-6);
// (a tenth of the run short of where it stopped: closer, another run of the same thing, its steps falling elsewhere, can
// stop there too)
const sooner = (f) => (started(f) && !f.far ? `, or stop sooner, at to: ${fig(within(f.time, 0.9))}` : '');
// the terminals whose drive the ramp moved: { name, k: 'V' | 'I', from, at, to }
const moved = (f) => ['V', 'I'].flatMap((k) => Object.keys(f.to[k] ?? {}).filter((n) => f.to[k][n] !== (f.from[k]?.[n] ?? 0)).map((name) => ({ name, k, from: f.from[k]?.[name] ?? 0, at: f.at[k][name], to: f.to[k][name] })));

const NEARER = 'Solve nearer settings first and go on from that result in small steps, dev.solve({ from: s, … }); new hardware moves by dev.edit and carry, not a new compile';
// (a cold run's other starts: not a steady solve where c0 has a shape, which that would mix away)
const SOLVED = 'Start from a solved state instead, from: dev.solve({ … })', SHAPED = 'Where c0 has a sharp step, spread it over a few cells (a table), or give the grid longer cells there, a larger hmin';
const notFound = (text, fix) => ({ code: 'solve.not-found', reason: `driftlet couldn't find a steady state ${text}`, fix });

const SAYS = {
  // --- the device's own limits
  depleted(f, c) {
    // (one room of ions: what passes steadily passes from the start. Beside another, or behind parts that trade slowly, a run
    // in time can empty a place the steady state refills)
    const rooms = c.spec.regions.filter((r) => !c.spec.materials[r.material].conductor).length;
    const hold = f.limit && !f.slow && rooms === 1 ? `Hold I: { ${key(f.terminal)}: ${fig(within(f.limit, 0.9))} }` : 'Hold a smaller current';
    return { code: 'limit.depleted', reason: `The run stopped at t = ${fig(f.time, 3)} s: the ${c.names(f.species)} ${c.at(f)} had run out. ${f.limit ? `About ${c.current(f.limit)} at '${f.terminal}' can be kept up steadily, not ${c.current(f.current)}` : `${c.current(f.current)} at '${f.terminal}' can't be kept up for long`}.`, fix: `${hold}${sooner(f)}.` };
  },
  saturated: (f, c) => ({ code: 'limit.saturated', reason: `The current at '${f.terminal}' ${f.flat ? 'levels off this way: it is about' : 'is about'} ${c.current(f.current)} at ${fig(f.volts, 2)} V, ${f.broken ? 'where a real device has long broken down' : 'the most looked at'}. No steady state is shown for ${c.current(f.asked)}.`,
    fix: `Hold the voltage instead, V: { ${key(f.terminal)}: … }, and read the current, or hold less, such as I: { ${key(f.terminal)}: ${fig(within(f.current, 0.9))} }.` }),
  full(f, c) {
    const what = c.names(f.species), where = spots(c.w.at(f.node));
    return { code: 'limit.full', reason: `The ${what} sites at ${where} are ${f.full ? 'full' : 'empty'} at t = ${fig(f.time, 3)} s: ${c.current(f.current)} at '${f.terminal}' ${f.full ? 'puts' : 'takes'} ${what} ${f.full ? 'in' : 'out'} faster than it spreads${f.most ? ` (this ${f.full ? 'full, it takes' : 'empty, it gives'} about ${c.current(Math.sign(f.current) * f.most)})` : ''}.`, fix: `Hold a smaller current${sooner(f)}.` };
  },
  charging(f) {
    const names = f.terminals.map((n) => `'${n}'`);
    return { code: 'steady.charging', reason: `There is no steady state: the current held at ${list(names)} has no way out of the device, so charge keeps building up there.`, fix: `Hold I: { ${f.terminals.map((n) => `${key(n)}: 0`).join(', ')} }, or use advance to watch it charge.` };
  },

  filling(f, c) {
    const lights = list(f.lights.map((n) => `'${n}'`)), many = f.lights.length > 1, what = c.names(f.species), they = f.species.length > 1 || /s$/.test(what);
    return { code: 'steady.filling', reason: `There is no steady state: the light${many ? 's' : ''} ${lights} ${many ? 'keep' : 'keeps'} ${f.more ? 'making' : 'using up'} ${what}, and nothing in the device ${f.more ? 'takes' : 'gives'} ${they ? 'them' : 'it'} back, so ${they ? 'they keep' : 'it keeps'} ${f.more ? 'building up' : 'running down'}.`,
      fix: `Give ${what} a way ${f.more ? 'out' : 'in'}: a reaction that ${f.more ? 'uses' : 'makes'} ${they ? 'them' : 'it'}, or a contact that passes ${they ? 'them' : 'it'}. Or use advance to watch.` };
  },

  // --- no answer found
  newton: (f, c) => (f.guessed ? notFound(`here. It started from a guess for ${c.names(f.guessed)}, which ${f.guessed.length > 1 ? 'have' : 'has'} no starting amount and which only reactions hold.`, `Give ${c.names(f.guessed)} a c0 near the steady state you expect.`)
    : f.wide ? notFound(`here. The concentration of ${c.names(f.wide)} differs by some ${fig(f.decades)} factors of ten between the two ends.`, 'Solve with the smaller end raised, then bring it down by dev.edit a few factors of ten at a time, next.solve({ from: next.carry(s) }) each time.')
    : notFound("here, which doesn't mean there is none.", `${NEARER}. Or try a finer grid.`)),
  ramp(f, c) {
    const m = moved(f), one = m.length === 1 ? m[0] : null, gone = f.electrode ? { species: f.electrode.all, where: f.electrode.where } : f.ranOut;
    const now = one ? `${one.k === 'I' ? c.current(one.to) : `${fig(one.to, 3)} V`} at '${one.name}'` : 'these settings', from = one ? fig(one.from, 3) : 'rest';
    const reached = one ? (one.k === 'I' ? c.current(one.at) : figVolts(one.at, 3)) : `${fig(100 * f.fraction)}% of the way`;
    const most = one?.k === 'I' ? one.at * (1 - f.over) : NaN; // (what the solution could carry, where coarse cells pass more)
    if (gone && f.limited && one?.k === 'I') return { code: 'limit.depleted', reason: `No steady state found for ${now}: as the current grows from ${from}, the ${c.names(gone.species)} ${c.at(gone)} ${gone.species.length > 1 || /s$/.test(c.names(gone.species)) ? 'run' : 'runs'} out at about ${c.current(most)}.`, fix: `Hold less, such as I: { ${key(one.name)}: ${fig(within(most, 0.9))} }, or use advance to watch it run out.` };
    // (a held current that a junction or a limit stops short of still has its voltage to hold)
    const other = one?.k === 'I' ? `Hold the voltage instead, V: { ${key(one.name)}: … }, and read the current` : 'Go there in small steps, each from the last result, dev.solve({ from: s, … })';
    if (!(Math.abs(f.fraction) >= 1e-3)) return notFound(`for ${now}: moving there from ${from} failed at once. There may still be one.`, `${other}, or try a finer grid.`);
    // (V climbs so too where what carries the current is nearly gone: no sign of a turn)
    const turns = f.turning && one && !(gone && !gone.band) ? ' The voltage was climbing ever faster there: the curve may turn back.' : '';
    return notFound(`for ${now}. It followed the device from ${from} to ${reached} and lost it there${gone && !gone.band ? `, the ${c.names(gone.species)} ${c.at(gone)} nearly gone` : ''}. There may still be one.${turns}`, turns ? `Follow the curve where it turns back: dev.branch({ from: s, terminal: '${one.name}', to: ${fig(one.to, 3)} }).` : `${other}, or try a finer grid.`);
  },
  unverified: () => ({ code: 'solve.unverified', reason: `driftlet came to a state whose flows in and out don't balance closely enough to trust, so it isn't shown.`, fix: `${NEARER}.` }),
  slow: (f, c) => ({ code: 'solve.slow', reason: `Only very slow flows set the ${c.names(f.species)} in ${c.region(f.node)}: ${figTime(f.time)} at their rate to settle. driftlet couldn't find where that ends, so nothing is shown.`, fix: `Over a much shorter time, advance shows ${f.species.length > 1 ? 'them' : 'it'} from c0 on. Or make what feeds ${f.species.length > 1 ? 'them' : 'it'} faster.` }),
  start: (f, c) => (c.verb === 'advance'
    ? { code: 'advance.start', reason: `driftlet couldn't set this device going at these settings.`, fix: `${f.shaped ? SHAPED : SOLVED}.` }
    : { code: 'solve.start', ...(f.how === 'c0' ? { reason: `Nothing reaches the ${c.names([f.species])} in ${c.region(f.node)}: ${NAMES[f.species] ? 'a contact has to pass them too, or ' : ''}how much is there to start with has to be given.`, fix: `${NAMES[f.species] ? `Let a contact pass them: ohmic(), its carriers left out, passes both electrons and holes. Or add` : 'Add'} ${c.names([f.species])} to the c0 of ${c.region(f.node)}.` }
      : f.how === 'crowded' ? { reason: `The amounts given in ${c.region(f.node)} already take up more room than it has.`, fix: `Give ${c.region(f.node)} a smaller c0.` }
      : f.how === 'level' ? { reason: `The settings ask for more ${c.names([f.species])} ${c.at(f)} than any amount of matter.`, fix: 'Check mu0 and the voltages for a wrong unit or sign. A carrier that no contact feeds starts from its region\'s c0: give it one.' }
      : f.how === 'statistics' ? { reason: "driftlet couldn't make a first guess for a device as crowded as this one.", fix: "Solve it with statistics left out of its materials, then put them in with dev.edit and go on from that state: next.solve({ from: next.carry(r) })." }
      : { reason: "driftlet couldn't make a first guess for this device: no starting level fits the amounts sealed in it.", fix: 'Check its c0 and mu0 for a wrong unit.' }) }),
  rest: () => ({ code: 'advance.start', reason: `driftlet couldn't find this device at rest, with no current, where a run at a set current starts.`, fix: 'Give it a start: dev.advance({ from: dev.solve({ V: … }), … }).' }),
  state: () => ({ code: 'from.unsteady', reason: "The state this was to start from doesn't hold together on this device, so a run can't start there.", fix: 'Settle it first: from: dev.solve({ from }).' }),
  unsteady: (f, c) => ({ code: 'from.unsteady', reason: `The state this was to start from isn't steady closely enough ${{ impedance: 'for an impedance', stability: 'to judge its stability', branch: 'to follow a curve from' }[c.verb] ?? 'for this'}.`, fix: 'Solve from it first: from: dev.solve({ from }).' }),
  budget: (f) => ({ code: 'solve.budget', reason: `Not finished: the ${fig(f.budgetMs, 4)} ms allowed ran out before the answer was found.`, fix: 'Give it a larger budgetMs, or call solve() without one.' }),
  unsupported: (f, c) => ({ code: 'drive.unsupported', reason: `driftlet can't yet find a steady state with a current set${f.terminal ? ` at '${f.terminal}'` : ''} on this kind of contact.`, fix: `Hold its voltage instead, V: { ${f.terminal ? key(f.terminal) : 'right'}: … }${c.verb === 'solve' ? ', or use advance' : ''}.` }),

  // --- steps in time
  lost(f, c) {
    if (f.species) return { code: 'advance.stopped', reason: `driftlet couldn't take this run past t = ${fig(f.time, 4)} s: its time steps stopped working there. By then the ${c.names(f.species)} ${c.at(f)} ${f.species.length > 1 ? 'were' : 'was'} nearly gone, which may be why.`, fix: `Hold a smaller current${sooner(f)}.` };
    // (a state just carried: what threw it was an edit, more likely than a drive)
    const next = f.cold ? (f.shaped ? SHAPED : SOLVED) : f.carried && !started(f) ? 'After an edit, solve on the edited device before running on, from: dev.solve({ from }), or make the edit in smaller ones; after a change of drive, ramp({ … }) from driftlet/kit' : `Change the drive more gently, by ramp({ … }) from driftlet/kit${sooner(f)}, or try a finer grid`;
    return { code: 'advance.stopped', reason: `driftlet couldn't ${started(f) ? `take this run past t = ${fig(f.time, 4)} s: its time steps stopped working there` : 'get this run started: its time steps stopped working at once'}, which isn't a finding about the device.`, fix: `${next}.` };
  },
  drifted: (f) => ({ code: 'advance.drifted', reason: `The run reached t = ${fig(f.time, 4)} s, but its rounding errors had grown past what can be trusted, so it isn't shown.`, fix: 'Run a shorter time, or with promise: false, whose steps fall elsewhere.' }),
  runaway(f, c) {
    const low = f.species ? `, the ${c.names(f.species)} ${c.at(f)} nearly gone` : '';
    return { code: 'advance.runaway', reason: `The run stopped at t = ${fig(f.time, 4)} s with the voltage at '${f.terminal}' running away (${fig(f.from, 3)} to ${fig(f.to, 3)} V)${low}.${f.unread ? '' : ` No steady state found for ${c.current(f.current)}.`}`, fix: `Hold a smaller current${sooner(f)}.` };
  },
  attempts: (f) => ({ code: 'advance.steps', reason: `Not finished: this run used up the ${fig(f.attempts, 6)} steps it is allowed at t = ${fig(f.time, 4)} of ${fig(f.to, 4)} s, though each step was working.`, fix: `${f.lowered ? 'Leave numerics: { maxAttempts } out' : `Allow more, numerics: { maxAttempts: ${fig(10 * f.attempts, 3)} }`}, or give a larger rtol.` }),
  clock: (f) => ({ code: 'advance.clock', reason: `The clock reads ${fig(f.time, 4)} s, too large a number to add so short a time to.`, fix: 'Start the clock again: dev.advance({ from: retime(r, 0), by: … }).' }),
  jump(f, c) {
    const one = f.terminals.length === 1 ? f.terminals[0] : null, host = (c.spec.warnings ?? []).some((x) => x.code === 'definition.host-mu0');
    if (host) return { code: 'advance.jump', reason: `driftlet couldn't find the voltage this current needs at t = ${fig(f.time, 4)} s${one ? ` ('${one.name}' at ${fig(one.to, 3)} ${c.amps})` : ''}. A standard potential far off its own voltage curve would do this, and one here is.`, fix: 'Give the mu0 that the warning definition.host-mu0 names, in r.warnings.' };
    return { code: 'advance.jump', reason: `driftlet couldn't take the jump in the drive at t = ${fig(f.time, 4)} s in one go${one ? ` ('${one.name}' from ${fig(one.from, 3)} to ${fig(one.to, 3)} ${one.kind === 'I' ? c.amps : 'V'})` : ''}.`, fix: `Ramp it over a short time instead${one ? `: ${one.kind}: { ${key(one.name)}: ramp({ from: ${fig(one.from, 3)}, to: ${fig(one.to, 3)}, start: ${fig(f.time, 4)}, duration }) }` : ', with ramp({ … }) from driftlet/kit'}.` };
  },
  accuracy(f, c) {
    const off = f.what === 'voltage' ? figVolts(f.error) : `${fig(f.error)} ${c.amps}`;
    return { code: 'advance.accuracy', reason: `The ${f.what} at '${f.terminal}' may be off by ${off} at t = ${fig(f.time, 4)} s, more than this run was asked to hold, so it isn't shown.`, fix: `${f.carriedIn ? `That error came in with from: run the calls before at a smaller rtol (${fig(f.rtol)} here), or add` : `Give a larger rtol than ${fig(f.rtol)}, or add`} promise: false for a run without this check.` };
  },
  unestimated: (f) => ({ code: 'advance.accuracy', reason: `driftlet couldn't tell how accurate the current at ${list(f.terminals.map((n) => `'${n}'`))} is${f.carried ? ', the estimate lost earlier in the run' : ''}, so the run isn't shown.`, fix: `Add promise: false for a run without this check${f.carried ? ', or start from dev.solve() again' : ''}.` }),

  // --- a state the model's own forms don't reach
  fold: () => ({ code: 'statistics.fold', reason: 'The ions here are too concentrated for the Debye–Hückel statistics, whose formula has no answer past a certain strength.', fix: 'Use less salt, a larger a, or leave statistics out of the material.' }),
  layer(f, c) {
    const face = `The double layer at face '${f.face}'`, region = c.w.region(f.region);
    // (in a run the current there is of the moment, no limit)
    if (f.how === 'drained') return { code: 'limit.depleted', reason: `The ${c.names(f.species)} at face '${f.face}' ${f.species.length > 1 ? 'have' : 'has'} run out${f.passed ? ' on the way there' : ''}${c.verb === 'advance' ? '' : `: about ${c.current(Math.abs(f.current))} is all that can reach it`}, and the formula for the double layer there can't follow it past that.`, fix: 'Use a smaller voltage or current.' };
    if (f.how === 'cell') return { code: 'grid.layer', reason: `The grid this was to be calculated on is too fine at face '${f.face}': the formula for the double layer there, with ${figVolts(Math.abs(f.drop))} across it, doesn't hold so close to the surface.`, fix: `Give ${region} a grid with ${cellOf(f, c)}: diffuse puts the whole layer inside its first cell, ${figLength(f.cell)} long here, which needs ${figLength(f.want)}.` };
    if (f.how === 'drop') return { code: 'layer.drop', reason: `${face} ${f.passed ? 'reaches' : 'has'} ${figVolts(Math.abs(f.drop))} across it${f.passed ? ' on the way there' : ''}, more than the formula used for it can describe here.`, fix: `Use a smaller voltage or current, or more salt, or give the material of ${region} an epsr in place of diffuse, to resolve the layer on the grid.` };
    if (f.how === 'reach') return { code: 'layer.reach', reason: `${face} is too thick for the formula used for it, a thin layer's: its Debye length is ${figLength(f.debye)}, in ${figLength(f.span)} of ${region}.`, fix: `${f.held ? 'Use a smaller current or more salt, make' : 'Use more salt, make'} ${region} longer, or give its material an epsr in place of diffuse, to resolve it on the grid.` };
    return { code: 'layer.curved', reason: `${face} is too curved for the formula used for it, a flat layer's: its Debye length is ${figLength(f.debye)} on a radius of ${figLength(f.radius)}.`, fix: `Use more salt, or give the material of ${region} an epsr in place of diffuse, to resolve the layer on the grid.` };
  },

  // --- impedance, stability, branch, carry
  points(f, c) {
    const at = f.rate !== undefined ? `s = ${fig(f.rate, 3)} + ${fig(f.omega, 3)}i s⁻¹` : `${fig(f.omega / (2 * Math.PI), 3)} Hz`;
    if (f.cause === 'dc') return { code: 'impedance.no-dc', reason: 'There is no impedance at 0 Hz here: a steady current would charge the device for ever, so Z grows without limit toward it.', fix: 'Start the list of frequencies above 0.' };
    if (f.cause?.behind) return { code: 'impedance.not-found', reason: `driftlet couldn't work out the impedance at ${at} with '${f.cause.behind}' behind a resistance.`, fix: `Hold its voltage instead, from: dev.solve({ from: r, V: { ${key(f.cause.behind)}: r.terminals${/^[A-Za-z_$][\w$]*$/.test(f.cause.behind) ? `.${f.cause.behind}` : `['${f.cause.behind}']`}.V }, R: { ${key(f.cause.behind)}: 0 } }), and add the resistance to Z.` };
    const which = f.failed === 1 ? at : `${f.failed} of the ${f.of} frequencies, the first ${at}`;
    const why = f.cause === 'slow' ? ', too slow for its arithmetic' : f.cause === 'still' ? ", where the voltage doesn't move at all" : '';
    return { code: 'impedance.not-found', reason: `driftlet couldn't work out the impedance at ${which}${why}.`, fix: `${f.failed < f.of ? `Leave such a frequency out of f${f.cause === 'slow' ? ' (f: 0 gives the steady limit)' : ''}` : f.cause === 'slow' ? 'Use higher frequencies, or f: 0 for the steady limit' : f.cause === 'still' ? 'Use other frequencies' : 'Try a finer grid, dev.regrid({ … })'}.` };
  },
  undecided(f, c) {
    const modes = c.raw.modes ?? [], n = modes.length, grows = modes.some((m) => (m.lambda?.re ?? m.re) > 10 * m.error);
    if (grows) return { code: 'stability.undecided', reason: "driftlet couldn't decide whether this steady state is stable: one disturbance it checked grows, but a second check says none can.", fix: 'Disturb the state a little, advance, and see whether it comes back.' };
    return { code: 'stability.undecided', reason: `driftlet couldn't decide whether this steady state is stable: ${n ? `${n > 1 ? `none of the ${n} disturbances` : 'the one disturbance'} it checked ${n > 1 ? 'is' : "isn't"} sure to grow, but it may have missed one` : 'it found no disturbance it could check'}${f.contour ? ", and the count of the growing ones couldn't be finished" : ''}.`, fix: `${f.contour ? 'Disturb the state a little, advance, and see whether it comes back' : 'contour: true counts the growing ones directly'}.` };
  },
  modes: (f) => ({ code: 'stability.modes', reason: `The state is ${f.verdict}, which was checked apart from the list of modes. ${f.resolved ? 'Those listed are good, but one that dies away more slowly may be missing' : `Not all ${f.asked} modes asked for were found, so the list may have gaps`}.`, fix: 'numerics: { dimension: 128 } searches wider.' }),
  counted: (f) => ({ code: 'stability.counted', reason: `The state is ${f.verdict}: with '${f.terminal}' held at its voltage every disturbance would die away, ${f.growing ? `but ${f.growing} ${f.growing > 1 ? 'grow' : 'grows'}` : 'and none grows'} ${f.behind ? 'with the resistance there' : 'with its current held instead'}.`, fix: 'Nothing needs mending: this says what the verdict rests on. contour: true asks for a second count, where it can.' }),
  search: () => ({ code: 'stability.failed', reason: "driftlet couldn't judge whether this steady state is stable: its search failed here.", fix: 'Disturb the state a little, advance, and see whether it comes back.' }),
  stuck: (f) => ({ code: 'branch.start', reason: `driftlet can't follow the curve from here: ${f.steep ? 'the voltage changes too steeply with the current at this point, or the curve turns back' : f.steep === undefined ? "it couldn't find which way the curve goes" : 'the curve turns back, or runs flat, right at this point'}.`, fix: f.steep ? 'Follow it in the voltage, from a state held at V: { … }.' : 'Start from a state a little to one side, from: dev.solve({ … }).' }),
  steps: (f, c) => ({ code: 'branch.steps', reason: `Not finished: the curve used up its ${f.maxSteps} steps at ${branchAt(f, c)}.`, fix: `The ${f.points} points so far are in r.points. Allow more with numerics: { maxSteps: ${fig(10 * f.maxSteps, 3)} }, or choose a nearer to.` }),
  stopped: (f, c) => ({ code: 'branch.stopped', reason: `driftlet lost the curve at ${branchAt(f, c)}, on its way to ${fig(f.to, 3)} ${f.unit}${f.ranOut && !f.ranOut.band ? `, where the ${c.names(f.ranOut.species)} ${c.at(f.ranOut)} had run out` : '; it may go on'}.`, fix: `r.points has what it found before. ${f.ranOut && !f.ranOut.band ? `Stop short of it, at to: ${fig(within(f.reached, 0.95, 3), 3)}` : 'Try a finer grid, or a to before that point'}.` }),
  mismatch: (f, c) => ({ code: 'branch.mismatch', reason: `The curve was followed to ${branchAt(f, c)}, but the count of growing disturbances doesn't add up near ${fig(f.at, 3)} V, so the stable and unstable marks there can't be trusted.`, fix: `Trace again with a smaller numerics: { maxDelta }, or stability: false for the curve alone.` }),
  unplaced: () => ({ code: 'carry.not-found', reason: "driftlet couldn't fit the old state onto the changed device.", fix: 'Make the change in smaller steps, carrying the state at each, or solve the new device from scratch: next.solve().' }),
  doping: (f) => ({ code: 'carry.not-found', reason: `The old state can't go on from here: the change alters the fixed charge of ${list(f.regions.map((r) => `region '${r}'`))} more than its mobile charges can balance at once.`, fix: 'Solve the new device from scratch: next.solve().' }),
};
// the grid options that give a layer's region an edge cell of the length it needs: hmax and the region's length over
// minCells cap that cell
function cellOf(f, c) {
  const own = { ...c.def?.grid, ...c.def?.regions?.[f.region]?.grid }, { length } = c.spec.regions[f.region], h = 1.2 * f.want;
  const hmax = own.hmax ?? (Object.keys(own).length && !unsized(own) ? Infinity : defaultSpacing(length).hmax), cells = own.minCells ?? DEFAULTS.minCells;
  return list([`${f.key}: ${fig(h)}`, ...(hmax < h ? [`hmax: ${fig(h)}`] : []), ...(length / cells < h ? [`minCells: ${Math.max(1, Math.floor(length / h))}`] : [])]);
}
const branchAt = (f, c) => `${fig(f.reached, 3)} ${f.unit === 'V' ? 'V' : c.amps} at '${f.terminal}'`;
