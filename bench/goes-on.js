// goes-on: does a page's slider go on? Every docs example's device and some of bench/families.js's, in the states a page
// holds them in, each generic edit (a tenth more length, half as much D again …): does the state carry, and does the
// next nanosecond run from it? bench/carry.js judges what a carry makes; this one, that there is one, so that a later version can't quietly refuse
// what this one carries.
//
//   states    (each one its own device steps on from: a beaker corroding for ever has a steady state, at 10¹² mol/m³, that no step leaves)
//             at rest; its first terminal open (1 µs); its last at 1 A/m² more (1 ns), or at nine tenths of a lit cell's current; each terminal 10 mV off behind 1e-3 Ω·m² (10 ns)
//   edits     each region's length; each face's, port's and contact's capacitance, area, rates and dipole; each material's ε, and
//             the D and μ° of its first three species
//
// Two versions are compared by going on, and where both go, by how far apart each terminal's V (mV) and its current (as a part of the largest
// there, past 1e-3 A/m²) come out at the end of that nanosecond.
//
//   npm run goes-on                            every case, and those that don't go
//   npm run goes-on -- --jobs 4                four at a time
//   npm run goes-on -- --wider 20              so many of each of bench/families.js's wider families (2)
//   npm run goes-on -- --against path          beside the src of another tree: who goes where the other doesn't, and the farthest apart
//   npm run goes-on -- "mos 8 | left behind R | regions/bulk/length"    one case: what it starts from, carries and steps to
//   npm run goes-on -- --check                 fails (exit 1) on a case that doesn't go and that bench/goes-on.json doesn't list
//   npm run goes-on -- --save                  write that list
import { readFileSync, writeFileSync } from 'node:fs';
import { spawn } from 'node:child_process';
import { pathToFileURL, fileURLToPath } from 'node:url';
import { resolve } from 'node:path';
import { families, wider, rng, hash } from './families.js';
import { blocksOf, local, entry } from '../test/docs-run.js';

const PAGES = ['README.md', ...['definition', 'faces', 'terminals', 'running', 'impedance', 'kit', 'checking', 'pages', 'templates-semiconductors', 'templates-electrochemistry', 'templates-physiology', 'visualization', 'statistics', 'alignment', 'conventions', 'experiments', 'numerics', 'reliability'].map((name) => `docs/${name}.md`)];
const EACH = 4, WIDE = +(process.argv[process.argv.indexOf('--wider') + 1] ?? 0) || 2, MORE = { mos: [8], junction: [4], echem: [13] }, STEPS = { promise: false, numerics: { maxAttempts: 800 } };

// --- the devices: [name, definition]
// (an example runs to the first device it compiles, whose definition is taken, by its words and not its line: pages move. One that never gets there is an error: a
// device no one judges passes everything)
const module64 = (code) => `data:text/javascript;base64,${Buffer.from(code).toString('base64')}`;
async function devices() {
  const { log } = console, out = [], seen = new Set(), shim = module64(`export * from '${entry('index')}'; export const compile = (def) => { throw Object.assign(new Error('taken'), { def }); };`);
  for (const page of PAGES) for (const { code, line } of blocksOf(readFileSync(new URL(`../${page}`, import.meta.url), 'utf8')).examples) {
    if (!/(?<![.\w])compile\(/.test(code)) continue;
    let def;
    console.log = () => {}; // (what it prints on its way)
    try { await import(module64(local(code).replaceAll(`'${entry('index')}'`, `'${shim}'`))); } catch (error) { if (!error.def) throw new Error(`${page}:${line}: ${error.message}`); def = error.def; } finally { console.log = log; }
    if (!def) throw new Error(`${page}:${line}: its example compiles no device`);
    // (by its numbers, not by which of them its writer gave: data.own)
    const id = hash(JSON.stringify(def, (k, v) => (typeof v === 'function' ? String(v) : k === 'own' ? undefined : v))).toString(16).padStart(8, '0');
    if (!seen.has(id)) { seen.add(id); out.push([`${page} ${id}`, def]); }
  }
  for (const name of Object.keys(families)) for (const k of [...Array(EACH).keys(), ...(MORE[name] ?? [])]) out.push([`${name} ${k}`, families[name](rng(hash(name) + k)).def]);
  for (const name of Object.keys(wider)) for (let k = 0; k < WIDE; k++) out.push([`${name} ${k}`, wider[name](rng(hash(name) + k)).def]);
  return out;
}

// --- what a page's sliders set: { path: value }
const num = (x) => typeof x === 'number' && Number.isFinite(x) && x !== 0, faster = (list) => list.map((q) => ({ ...q, k0: q.k0 * 2 })), keyed = (x) => (x && !Array.isArray(x) ? Object.entries(x) : []);
function editsOf(def) {
  const out = {}, by = (path, v, f) => { if (num(v)) out[path] = f * v; };
  for (const r of def.regions ?? []) by(`regions/${r.name}/length`, r.length, 1.1);
  for (const [kind, list] of [['interfaces', keyed(def.interfaces)], ['ports', keyed(def.ports)], ['contacts', keyed(def.contacts)]]) for (const [name, q] of list) {
    by(`${kind}/${name}/capacitance/C`, q?.capacitance?.C, 1.2); by(`${kind}/${name}/area`, q?.area, 1.25);
    if (num(q?.reactions?.[0]?.k0)) out[`${kind}/${name}/reactions`] = faster(q.reactions);
    if (kind === 'interfaces' && typeof q?.dipole === 'number') out[`${kind}/${name}/dipole`] = q.dipole + 0.01;
  }
  for (const [name, m] of keyed(def.materials)) {
    by(`materials/${name}/epsr`, m?.epsr, 1.1);
    for (const [s, q] of keyed(m?.inserted)) { by(`materials/${name}/inserted/${s}/D`, q.D, 1.5); by(`materials/${name}/inserted/${s}/cMax`, q.cMax, 1.1); if (typeof q.g === 'number') out[`materials/${name}/inserted/${s}/g`] = q.g + 0.2; }
    for (const [k, q] of (m?.statistics ?? []).entries()) if (num(q.cMax) || num(q.a)) out[`materials/${name}/statistics`] = m.statistics.map((v, j) => (j === k ? { ...v, ...(num(v.cMax) && { cMax: 1.2 * v.cMax }), ...(num(v.a) && { a: 1.1 * v.a }) } : v));
    for (const [s, q] of keyed(m?.species).slice(0, 3)) { by(`materials/${name}/species/${s}/D`, q?.D, 1.5); if (typeof q?.mu0 === 'number') out[`materials/${name}/species/${s}/mu0`] = q.mu0 + 500; }
  }
  return out;
}

// --- one device's cases, { id, why (null: it goes), at: [[V, I] a terminal] }
function* casesOf(compile, name, def, only = null, aside = []) {
  let dev, rest;
  try { dev = compile(def); rest = dev.solve(); } catch { return; }
  if (!rest.ok) return;
  const names = Object.keys(rest.terminals), states = { rest: () => rest }, from = (o) => () => dev.advance({ from: rest, ...STEPS, ...o });
  // (a terminal that can pass nothing takes I: 0 and no other: at rest is where it is)
  const passes = (t) => { try { dev.solve({ from: rest, I: { [t]: 1 }, budgetMs: 0 }); return true; } catch { return false; } };
  if (passes(names[0])) states[`${names[0]} open`] = from({ by: 1e-6, I: { [names[0]]: 0 } });
  // (a lit cell at rest is at its short circuit, the most its carriers deliver: 1 A/m² past that no edit that flattens them by
  // 1e-5 leaves an answer, so it's held at nine tenths, under load)
  const I = rest.terminals[names.at(-1)].current || 0;
  states[`${names.at(-1)} 1 A`] = from({ by: 1e-9, I: { [names.at(-1)]: dev.definition.light ? 0.9 * I : I + 1 } });
  for (const t of names) states[`${t} behind R`] = from({ by: 1e-8, V: { [t]: (rest.terminals[t].V || 0) + 0.01 }, R: { [t]: 1e-3 } });
  const from0 = [];
  for (const [how, make] of Object.entries(states)) {
    if (only && only.how !== how) continue;
    let state;
    try { state = make(); } catch { continue; }
    if (state.ok && dev.advance({ from: state, by: 1e-9, ...STEPS }).ok) from0.push([how, state]); else aside.push(how);
  }
  // (one edited device at a time: a page's worth of them held together is gigabytes)
  for (const [path, v] of from0.length ? Object.entries(editsOf(dev.definition)) : []) {
    if (only && only.path !== path) continue;
    let next;
    try { next = dev.edit({ [path]: v }); } catch { continue; } // (a length its ports' windows no longer lie in)
    for (const [how, state] of from0) {
      let why = null, at = null, carried, on;
      try {
        carried = next.carry(state);
        if (!carried.ok) why = carried.reason;
        // (a stall that isn't there from a start a hair away, 1e-14 RT, is a coin's, not the carry's)
        else { for (const hair of [0, 1e-14, -1e-14]) { on = next.advance({ from: hair ? { ...carried.state, uLo: carried.state.uLo.map((v, r) => v + (r % 5 ? 0 : hair)) } : carried, by: 1e-9, ...STEPS }); if (on.ok) break; } if (on.ok) at = names.map((t) => [on.terminals[t].V, on.terminals[t].current]); else why = `advance: ${on.reason}`; }
      } catch (error) { why = `threw ${error.name}: ${error.message}`; }
      yield { id: `${name} | ${how} | ${path}`, why: why && why.slice(0, 160), at, ...(only && { state, carried, on }) };
    }
  }
}

// --- run
const argv = process.argv.slice(2), flag = (name) => { const k = argv.indexOf(`--${name}`); return k < 0 ? undefined : argv[k + 1]; }, has = (name) => argv.includes(`--${name}`);
const file = new URL('./goes-on.json', import.meta.url), here = fileURLToPath(new URL('..', import.meta.url)), jobs = +(flag('jobs') ?? 1), one = argv.find((a) => a.includes(' | '));
const compileOf = async (tree) => (await import(pathToFileURL(resolve(tree, 'src/index.js')).href)).compile;

async function run(tree) {
  const text = await Promise.all(Array.from({ length: jobs }, (_, a) => new Promise((done, fail) => { let out = ''; const p = spawn(process.execPath, [fileURLToPath(import.meta.url), '--tree', tree, '--wider', String(WIDE), '--shard', `${a}/${jobs}`], { stdio: ['ignore', 'pipe', 'inherit'] }); p.stdout.on('data', (d) => { out += d; }); p.on('close', (code) => (code ? fail(new Error(`a worker ended with ${code}`)) : done(out))); })));
  const all = new Map(text.join('').trim().split('\n').map((line) => JSON.parse(line)).sort((a, b) => (a.id < b.id ? -1 : 1)).map((q) => [q.id, q]));
  const aside = [...all.values()].filter((q) => q.aside).map(({ id }) => id);
  for (const id of aside) all.delete(id);
  return Object.assign(all, { aside });
}
const list = (all) => [...all.values()].filter(({ why }) => why), words = ({ id, why }) => `  ${id} :: ${why}`;

if (flag('shard')) {
  const [a, b] = flag('shard').split('/').map(Number), compile = await compileOf(flag('tree'));
  for (const [k, [name, def]] of (await devices()).entries()) if (k % b === a) { const aside = []; for (const q of casesOf(compile, name, def, null, aside)) process.stdout.write(`${JSON.stringify(q)}\n`); for (const how of aside) process.stdout.write(`${JSON.stringify({ id: `${name} | ${how}`, aside: true })}\n`); }
} else if (one) {
  const [name, how, path] = one.split(' | '), def = (await devices()).find(([id]) => id === name)?.[1];
  if (!def) throw new Error(`no device ${JSON.stringify(name)}: ${(await devices()).map(([id]) => id).join(', ')}`);
  for (const tree of [here, ...(flag('against') ? [flag('against')] : [])]) for (const { why, state, carried, on } of casesOf(await compileOf(tree), name, def, { how, path })) {
    const read = (r) => Object.entries(r.terminals).map(([t, q]) => `${t} ${q.V.toPrecision(7)} V ${q.current?.toPrecision(5)} A/m²`).join(', ');
    console.log(`${tree}\n  the state   ${read(state)}\n  carried     ${carried?.ok ? `${read(carried)} ${carried.warnings.map((w) => w.code).join(' ')}` : why}\n  1 ns on     ${on?.ok ? read(on) : why}`);
  }
} else {
  const t0 = performance.now(), now = await run(here), stuck = list(now);
  const all = (await devices()).map(([name]) => name), judged = new Set([...now.keys()].map((id) => id.split(' | ')[0])), none = all.filter((name) => !judged.has(name));
  if (now.aside.length) console.log(`Set aside, states their own device doesn't step from: ${now.aside.join('; ')}`);
  console.log(`${now.size - stuck.length} of ${now.size} cases go on, ${judged.size} devices${none.length ? ` (no rest to start from, or nothing to edit: ${none.join(', ')})` : ''}, ${((performance.now() - t0) / 1000).toFixed(0)} s`);
  if (flag('against')) {
    const then = await run(resolve(flag('against'))), both = [...now.values()].filter(({ id }) => then.has(id)), lost = both.filter(({ id, why }) => why && !then.get(id).why), won = both.filter(({ id, why }) => !why && then.get(id).why);
    console.log(`${flag('against')}: ${then.size - list(then).length} of ${then.size}. Of the ${both.length} both have, ${won.length} go here and not there, ${lost.length} there and not here${lost.length ? `:\n${lost.map(words).join('\n')}` : ''}`);
    const apart = both.filter(({ id, why }) => !why && !then.get(id).why).map(({ id, at }) => {
      const was = then.get(id).at, most = [...at, ...was].reduce((m, [, i]) => Math.max(m, Math.abs(i)), 1e-3);
      return { id, mV: 1e3 * at.reduce((m, [v], t) => Math.max(m, Math.abs(v - was[t][0])), 0), part: at.reduce((m, [, i], t) => Math.max(m, Math.abs(i - was[t][1]) / most), 0) };
    });
    for (const [key, unit] of [['mV', 'mV of V'], ['part', 'of the largest current']]) {
      apart.sort((a, b) => b[key] - a[key]);
      console.log(`Where both go, apart by ${unit}: half of them ${apart[apart.length >> 1]?.[key].toPrecision(2)}, one in twenty ${apart[Math.floor(apart.length / 20)]?.[key].toPrecision(2)}, the farthest\n${apart.slice(0, 8).map((q) => `  ${q.id} :: ${q[key].toPrecision(3)}`).join('\n')}`);
    }
  } else if (has('check')) {
    const saved = JSON.parse(readFileSync(file, 'utf8')), known = new Set(Object.keys(saved.stuck)), fresh = stuck.filter(({ id }) => !known.has(id)), mended = [...known].filter((id) => now.has(id) && !now.get(id).why);
    if (mended.length) console.log(`Going on now, and listed in bench/goes-on.json (save it):\n${mended.map((id) => `  ${id}`).join('\n')}`);
    if (now.size < 0.95 * saved.of) { console.log(`Fewer cases than the ${saved.of} of bench/goes-on.json`); process.exitCode = 1; }
    if (fresh.length) { console.log(`Not going on, and not listed there:\n${fresh.map(words).join('\n')}`); process.exitCode = 1; } else console.log('None beyond those bench/goes-on.json lists.');
  } else console.log(stuck.map(words).join('\n'));
  if (has('save')) { writeFileSync(file, `${JSON.stringify({ of: now.size, stuck: Object.fromEntries(stuck.map(({ id, why }) => [id, why.replace(/[0-9.]+e-?\d+|\d+\.\d+/g, '#').slice(0, 100)])) }, null, 1)}\n`); console.log('Saved bench/goes-on.json'); }
}
