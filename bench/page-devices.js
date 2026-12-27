// pages's devices (bench/pages.js): the ones we ship, whose settings real pages copy, and bench/families.js's random ones,
// each with what a page would put on its sliders.
//
// A shipped device is the first a template or a demo compiles, taken from the page itself as it stands: its script runs with a
// compile() that keeps the definition and stops there, so a page that changes changes here too.
//
//   drives   terminal → [lo, hi] (V), about its open circuit's where about is 'rest'
//   currents terminal → [lo, hi] (A/m², or A with a geometry)
//   light    true: a slider on its light
//   t        how long a run on its page lasts, s
//   settle   s: it has no rest to solve for (a nerve without pumps, a drop as it lands): its run starts from c0, after this long
//   kick     terminal → a pulse's height (its current)
import { readFileSync } from 'node:fs';
import { pathToFileURL } from 'node:url';
import { families as six, wider, rng, hash } from './families.js';

const SEMI = 'docs/templates-semiconductors.md', ELECTRO = 'docs/templates-electrochemistry.md', PHYS = 'docs/templates-physiology.md', FACES = 'docs/faces.md', LLMS = 'llms.txt', rest = 'rest';
// [page, heading (a demo has none), what its sliders do]
export const SHIPPED = [
  [SEMI, 'a pn junction, swept', { drives: { right: [-0.5, 0.7] }, t: 1e-8 }],
  [LLMS, 'a solar cell, swept in a Worker', { drives: { right: [0, 0.6] }, light: true, t: 1e-5 }],
  [LLMS, 'a page that asks, then plays', { drives: { left: [-0.3, 0.5] }, about: rest, currents: { left: [-4, 8] }, t: 0.75 }], // (iron at a wire in stirred water)
  [SEMI, 'a Schottky diode', { drives: { left: [-0.5, 0.4] }, t: 1e-9 }],
  [SEMI, 'a MOS capacitor', { drives: { right: [-2, 3] }, t: 1e-6 }],
  [SEMI, 'a thin-film transistor', { drives: { gate: [0, 5], right: [0, 5] }, t: 1e-5 }],
  [SEMI, 'a bipolar transistor', { drives: { base: [0, 0.7], right: [0, 3] }, t: 1e-6 }],
  [SEMI, 'traps in a layer of holes alone', { drives: { left: [0, 5] }, t: 1e-6 }],
  [SEMI, 'a lamp switched off', { light: true, t: 1.6e-4 }],
  [SEMI, 'a light-emitting diode', { currents: { right: [0, 3e5] }, t: 1e-8 }],
  [SEMI, 'a lit semiconductor in water', { drives: { right: [-0.5, 0.5] }, about: rest, light: true, t: 1e-4 }],
  [SEMI, "a semiconductor electrode's Mott", { drives: { left: [-0.5, 1] }, t: 1e-3 }],
  [ELECTRO, 'two metals and a load', { drives: { right: [-0.3, 0.3] }, about: rest, t: 60 }],
  [FACES, 'Two silver electrodes', { drives: { right: [-0.2, 0.2] }, t: 1 }],
  [ELECTRO, 'a cyclic voltammogram', { drives: { left: [-0.4, 0.4] }, about: rest, t: 10 }],
  [ELECTRO, "an electrode's double-layer capacitance", { drives: { left: [-0.4, 0.4] }, about: rest, t: 1e-2 }],
  [ELECTRO, 'a supercapacitor', { drives: { plus: [0, 1] }, t: 1 }],
  [ELECTRO, 'corrosion under a drop', { settle: 60, t: 600 }],
  [ELECTRO, 'a concentration cell', { currents: { right: [-1, 1] }, t: 1e4 }],
  [ELECTRO, 'an ion-exchange membrane', { drives: { left: [-1, 1] }, t: 60 }],
  [ELECTRO, "a battery's electrolyte", { drives: { right: [-0.1, 0.1] }, currents: { right: [-60, 60] }, t: 200 }],
  [ELECTRO, 'a battery particle', { particle: true, t: 3600 }],
  [ELECTRO, 'a film that ions and electrons enter', { drives: { left: [2.2, 3.2] }, t: 60 }],
  [PHYS, "a cell membrane's resting potential", { t: 1 }],
  [PHYS, 'a voltage clamp', { drives: { right: [-0.1, 0.05] }, t: 0.02 }],
  [PHYS, 'a nerve given two kicks', { currents: { right: [0, 0.2] }, kick: { right: 0.3 }, t: 0.03 }],
  [PHYS, 'an action potential (GHK', { currents: { pipette: [0, 0.1] }, kick: { pipette: 0.1 }, settle: 0.02, t: 0.03 }],
  [PHYS, 'an action potential travelling', { currents: { stim: [0, 10] }, kick: { stim: 30 }, settle: 0.03, t: 0.006 }],
  [PHYS, 'one axon, several ports', { currents: { stim: [0, 10] }, kick: { stim: 30 }, settle: 0.03, t: 0.006 }],
  [PHYS, 'a passive dendrite', { currents: { left: [-50, 50] }, t: 0.1 }],
  ['demos/axon.html', null, { currents: { stim: [0, 0.2] }, kick: { stim: 0.2 }, settle: 0.02, t: 0.03 }],
  ['demos/bistable.html', null, { drives: { left: [-1.6, 0] }, t: 10 }],
  ['demos/cell.html', null, { t: 100 }],
  ['demos/channel.html', null, { drives: { right: [-0.2, 0.2] }, t: 1e-6 }],
  ['demos/charging-starter.html', null, { drives: { left: [-0.2, 0.2] }, t: 1e-6 }],
  ['demos/chidsey.html', null, { drives: { left: [-0.9, 0.9] }, about: rest, t: 1 }],
  ['demos/corrosion.html', null, { drives: { left: [-0.25, 0.15] }, about: rest, t: 100 }],
  ['demos/daniell.html', null, { drives: { right: [-0.5, 0.5] }, about: rest, t: 3600 }],
  ['demos/double-layer.html', null, { drives: { left: [-1, 1] }, t: 1e-6 }],
  ['demos/double-layer-starter.html', null, { drives: { left: [-0.3, 0.3] }, t: 1e-6 }],
  ['demos/frumkin.html', null, { drives: { left: [-0.8, 0.6] }, about: rest, t: 1 }],
  ['demos/hbt.html', null, { drives: { base: [0.95, 1.25], right: [0, 3] }, t: 1e-10 }],
  ['demos/hydrogen.html', null, { drives: { left: [-0.4, 0.1] }, about: rest, t: 1 }],
  ['demos/impedance.html', null, { drives: { right: [-0.1, 0.1] }, t: 1 }],
  ['demos/insertion.html', null, { particle: true, t: 3600 }],
  ['demos/junction.html', null, { currents: { right: [-1, 1] }, t: 600 }],
  ['demos/lithium.html', null, { drives: { left: [-0.6, 0.3] }, t: 10 }],
  ['demos/membrane.html', null, { currents: { right: [-10, 10] }, t: 60 }],
  ['demos/mos.html', null, { drives: { right: [-3, 2] }, t: 1e-6 }],
  ['demos/mott-schottky.html', null, { drives: { left: [-0.5, 1] }, t: 1e-3 }],
  ['demos/myelin.html', null, { currents: { stim: [0, 30] }, kick: { stim: 100 }, settle: 0.03, t: 0.002 }],
  ['demos/organic.html', null, { drives: { right: [-0.6, 0] }, light: true, t: 1e-7 }],
  ['demos/perovskite.html', null, { drives: { right: [0, 1.2] }, light: true, t: 10 }],
  ['demos/pn.html', null, { drives: { right: [-1, 0.7] }, t: 1e-8 }],
  ['demos/propagation.html', null, { currents: { stim: [0, 10] }, kick: { stim: 30 }, settle: 0.03, t: 0.006 }],
  ['demos/randles.html', null, { drives: { left: [-0.3, 0.3] }, about: rest, t: 1 }],
  ['demos/rde.html', null, { drives: { left: [-0.3, 0.1] }, t: 1 }],
  ['demos/redox.html', null, { drives: { left: [-0.3, 0.3] }, about: rest, t: 10 }],
  ['demos/saturation.html', null, { drives: { right: [-0.2, 0.2] }, t: 1 }],
  ['demos/solar-starter.html', null, { drives: { right: [0, 0.65] }, t: 1e-5 }],
  ['demos/solar.html', null, { drives: { right: [0, 0.65] }, light: true, t: 1e-5 }],
  ['demos/stack.html', null, { currents: { right: [-85, 85] }, t: 100 }],
  ['demos/starter.html', null, { drives: { right: [-0.5, 0.7] }, t: 1e-8 }],
  ['demos/steps.html', null, { drives: { left: [-0.5, 0.2] }, about: rest, t: 1 }],
];
export const nameOf = ([page, heading]) => (heading ? `${page.replace(/^docs\/templates-|\.md$|\.txt$/g, '')}: ${heading}` : page.replace(/\.html$/, ''));

// the families' sliders: a page's range of volts about 0 (or its open circuit), where the draw's one bias is a point of it
const REACH = { semi: [-1, 0.6], mos: [-2, 2], cell: [-0.3, 0.3], echem: [-0.2, 0.2], react: [-0.05, 0.05], membrane: [-0.1, 0.05], electrode: [-0.3, 0.3], crowd: [-0.2, 0.2], mixture: [-0.05, 0.05], graded: [-0.6, 0.6], porous: [-0.3, 0.3], flow: [-0.1, 0.1] };
const FAMILIES = { ...six, ...wider };
export const familyNames = Object.keys(FAMILIES);

const url = (s) => `data:text/javascript;base64,${Buffer.from(s).toString('base64')}`;
let runs = 0;
/** The first definition a page's script compiles. root: the tree it stands in (a URL ending in /). */
async function captured([page, heading], root) {
  const text = readFileSync(new URL(page, root), 'utf8'), at = (n) => new URL(`src/${n}.js`, root).href, stop = new Error('captured'), kept = [];
  let code, whole = !heading; // whole: a page, run on a stand-in DOM
  if (heading) {
    const from = text.search(new RegExp(`^##+ (Template: )?${heading.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}`, 'm')), block = from < 0 ? null : /```(js|html)(?: figure=[\w-]+)?\n([\s\S]*?)```/.exec(text.slice(from));
    if (!block) throw new Error(`${page} has no example under "${heading}"`);
    whole = block[1] === 'html';
    code = block[2];
  } else code = text;
  const key = `__page${++runs}`;
  // (the stand-in page waits a second for a drawing: it has one)
  globalThis[key] = (d) => { kept.push(d); if (whole) document.getElementById(key).innerHTML = '<svg>'; throw stop; };
  const shim = (n, name) => url(`export * from '${at(n)}'; export const ${name} = globalThis.${key};`), shims = { index: shim('index', 'compile'), kit: shim('kit', 'live'), worker: shim('worker', 'compileInWorker'), plot: at('plot') };
  code = code.replaceAll(/from 'driftlet(?:\/(\w+))?'/g, (_, n) => `from '${shims[n ?? 'index']}'`).replaceAll(/'https:\/\/cdn[^']+\/(\w+)\.js'/g, (_, n) => `'${shims[n]}'`).replaceAll(/'\.\.\/src\/(\w+)\.js'/g, (_, n) => `'${shims[n] ?? at(n)}'`);
  try {
    if (!whole) await import(url(`${code}\n// ${runs}`));
    else await (await import(new URL('tools/demo-page.js', root).href)).runPage(code, { frames: 0, settle: 0, root: new URL(root).pathname });
  } catch (error) { if (error !== stop) throw error; } finally { delete globalThis[key]; }
  if (!kept.length) throw new Error(`${page}${heading ? `, "${heading}"` : ''} compiled nothing`);
  return structuredClone(kept[0]);
}
const taken = new Map();

/** A device and its sliders by name: { name, def, drives, currents, about, light, t, settle, kick, area }. */
export async function deviceOf(name, root) {
  const shipped = SHIPPED.find((s) => nameOf(s) === name);
  if (shipped) {
    if (!taken.has(name)) taken.set(name, await captured(shipped, root));
    const def = structuredClone(taken.get(name));
    return { name, kind: name, def, ...shipped[2] };
  }
  const [family, k] = name.split(' ');
  if (!FAMILIES[family]) throw new Error(`no device "${name}": a family's case ("semi 17": ${familyNames.join(', ')}), or a shipped one's name`);
  const { def, plan } = FAMILIES[family](rng(hash(family) + +k)), reach = REACH[family], out = { name, kind: family, def, t: plan.t * 5, area: plan.area };
  if (plan.cycle) return { ...out, particle: true, cycle: { I: plan.cycle.I, V: [plan.cycle.low, plan.cycle.high] }, t: plan.cycle.of / plan.cycle.I };
  if (def.light) out.light = true;
  if (reach && plan.side && !plan.noSeriesR && !plan.transientOnly) { out.drives = { [plan.side]: reach }; if (plan.relative) out.about = rest; }
  return out;
}
export { rng, hash };
