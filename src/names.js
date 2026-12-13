// The definition's names for the solver's internal keys, in every message a user reads.
//
// CONTRACT
//
// named(spec, text) → text with every internal key the records and the layout use (features.js:
// 'eta@g:i', 'amount@g:i', 'phi@g', 'face@f:N:i', 'gate@f:k', 'V@left', …, and the record and channel
// ids 'region:r', 'sg@g:i', 'bv0@f', 'contact:left', 'port:base', …) replaced by what the definition
// calls it: a region by its name ("region 'cell'"), a face by its key ("face 'Pt|water'"), a species
// by its name, a terminal by its name, a node by its x (and its index, which indexes every profile),
// a reaction by its definition path (bulkReactions[0], reactions[1] on a face or port). spec is the
// normalised definition (definition.js: regions, faces, species, ports, light, grid), so compile can
// name a refusal before a model exists. What it returns contains no key RAW matches, so naming twice
// changes nothing (a verb that quotes another's reason). Text with no key is returned as it is.
//
// RAW matches any internal key (a test scans every refusal the suite provokes with it); KEY_PATTERNS
// is the list named() rewrites, one per key family, in the order tried. A key family features.js adds
// without a pattern here is caught by that scan, not silently passed.
//
// told(spec, result) → the result with its reason and each warning's message, detail and where named (a message's places
// in a reader's words: plain-words.js spots), and
// warnings an array, empty where there are none (the verbs' exits: a warning is { code, message,
// where?, …its numbers }, conditions.js cautions and each verb's own); observe(sink) installs a function that sees every named refusal and warning (null to
// remove): the scan's hook, nothing in the library sets one; observed(entry) tells it of a message made elsewhere (a refusal's
// page words: refusals.js).

import { spots } from './plain-words.js';

const sinks = { refusal: null };
export function observe(sink) { sinks.refusal = sink; }
export function observed(entry) { sinks.refusal?.(entry); }

function metres(x) {
  const a = Math.abs(x);
  const [s, u] = a === 0 ? [1, 'm'] : a < 1e-6 ? [1e9, 'nm'] : a < 1e-3 ? [1e6, 'µm'] : a < 1 ? [1e3, 'mm'] : [1, 'm'];
  return `${Number((x * s).toPrecision(4))} ${u}`;
}

// A species' name by its index: a device species', or past them an electrode's surface species (a
// port's or a conductor face's, definition.js: each its own index), with its owner.
export function speciesLabel(spec, i) {
  if (spec.species[i]) return spec.species[i].name;
  for (const p of spec.ports ?? []) for (const sf of p.surface ?? []) if (sf.index === i) return `${sf.name} (a surface species of port '${p.name}')`;
  for (const fc of spec.faces ?? []) for (const sf of fc.surface ?? []) if (sf.index === i) return `${sf.name} (a surface species of face '${fc.name}')`;
  return `species ${i}`;
}

function context(spec) {
  const { regions, faces = [], species, grid, ports = [], light = [] } = spec;
  const regionOf = (g) => {
    for (let r = 0; r < regions.length; r++) if (g >= grid.regionStart[r] && g <= grid.regionEnd[r]) return r;
    return -1;
  };
  // (a region the definition left unnamed is its path; normalize calls it 'region r')
  const region = (r) => (!regions[r] ? `region ${r}` : regions[r].name === `region ${r}` ? `regions[${r}]` : `region '${regions[r].name}'`);
  const sp = (i) => (species[i] ? species[i].name : speciesLabel(spec, Number(i)));
  const at = (g) => {
    g = Number(g);
    if (!(g >= 0 && g < grid.x.length)) return `node ${g}`;
    const r = regionOf(g), lo = grid.regionStart[r], hi = grid.regionEnd[r];
    // (a node at a face's edge: the region's own end)
    return `x = ${metres(grid.x[g])} (node ${g}${r >= 0 ? `, ${g === lo ? 'the left end of ' : g === hi ? 'the right end of ' : ''}${region(r)}` : ''})`;
  };
  const span = (g) => `from x = ${metres(grid.x[Number(g)])} to ${metres(grid.x[Number(g) + 1])} (nodes ${g}–${Number(g) + 1}, ${region(regionOf(Number(g)))})`;
  const face = (f) => (!faces[f] ? `face ${f}` : regions[f]?.name === `region ${f}` || regions[Number(f) + 1]?.name === `region ${Number(f) + 1}` ? `interfaces[${f}]` : `face '${faces[f].name}'`);
  const sideOf = (f, side) => {
    const k = side === 'left' ? f : side === 'right' ? Number(f) + 1 : NaN;
    return regions[k] ? `on its ${side} side (${region(k)})` : `on its ${side} side`;
  };
  const gate = (f, k) => {
    const g = faces[f]?.gates?.[k];
    return `gate ${g?.name !== undefined ? `'${g.name}'` : k} of ${face(f)}`;
  };
  const isPort = (n) => ports.some((p) => p.name === n);
  const terminal = (n) => (n === 'left' || n === 'right') && !isPort(n) ? `contact '${n}'` : `port '${n}'`;
  const lightNamed = (n) => light.some((l) => l.name === n);
  // (a port's gate or surface species by its name, its index where it has none)
  const portPart = (n, part, q) => { const x = ports.find((p) => p.name === n)?.[part]?.[q]; return x?.name !== undefined ? `'${x.name}'` : q; };
  // (a conductor face's surface species by its name)
  const facePart = (f, q) => { const x = faces[f]?.surface?.[q]; return x?.name !== undefined ? `'${x.name}'` : q; };
  return { region, sp, at, span, face, sideOf, gate, terminal, isPort, lightNamed, portPart, facePart };
}

const N = '(\\d+)', SIDE = '(left|right)', NAME = "([^\\s:@,;()'\"›]+)";
const re = (s) => new RegExp(s, 'g');

// [pattern, (ctx, ...groups) → words]: specific families before the general ones they'd otherwise
// split (face@f:N:i before face@f:D; pbv/bv before their bare forms)
export const KEY_PATTERNS = [
  [re(`\\bface@${N}:N:${N}\\b`), (c, f, i) => `the flux of ${c.sp(i)} across ${c.face(f)}`],
  [re(`\\bface@${N}:D\\b`), (c, f) => `the displacement across ${c.face(f)}`],
  [re(`\\bfaceN@${N}:${N}\\b`), (c, f, i) => `the passage of ${c.sp(i)} across ${c.face(f)}`],
  [re(`\\bfaceD@${N}\\b`), (c, f) => `the displacement of ${c.face(f)}`],
  [re(`\\bfaceC@${N}\\b`), (c, f) => `the capacitor of ${c.face(f)}`],
  [re(`\\bdiffuse@${N}:${SIDE}:${N}\\b`), (c, f, s, i) => `the excess of ${c.sp(i)} in the diffuse layer of ${c.face(f)} ${c.sideOf(f, s)}`],
  [re(`\\bdiffuse@${N}:${SIDE}\\b`), (c, f, s) => `the diffuse layer of ${c.face(f)} ${c.sideOf(f, s)}`],
  [re(`\\binnerC@${N}:${SIDE}\\b`), (c, f, s) => `the inner-plane capacitor of ${c.face(f)} ${c.sideOf(f, s)}`],
  [re(`\\binner@${N}:${SIDE}\\b`), (c, f, s) => `φ at the inner plane of ${c.face(f)} ${c.sideOf(f, s)}`],
  [re(`\\badsorb@${N}:${SIDE}\\b`), (c, f, s) => `the adsorption at ${c.face(f)} ${c.sideOf(f, s)}`],
  [re(`\\bads@${N}:${SIDE}\\b`), (c, f, s) => `the adsorbate on the inner plane of ${c.face(f)} ${c.sideOf(f, s)}`],
  [re(`\\bplane@${N}:${SIDE}\\b`), (c, f, s) => `φ at the plane of ${c.face(f)} ${c.sideOf(f, s)}`],
  [re(`\\bgate@${N}:${N}\\b`), (c, f, k) => c.gate(f, k)],
  [re(`\\blink@${N}:${N}\\b`), (c, f, i) => `the link for ${c.sp(i)} across ${c.face(f)}`],
  [re(`\\bsurface@${N}\\b`), (c, f) => `the surface charge of ${c.face(f)}`],
  [re(`\\bfsurf@${N}:${N}\\b`), (c, f, q) => `the level of surface species ${c.facePart(f, q)} of ${c.face(f)}`],
  [re(`\\bfsurf@${N}\\b`), (c, f) => `the surface of ${c.face(f)}`],
  [re(`\\bfcov@${N}:${N}\\b`), (c, f, q) => `the coverage of surface species ${c.facePart(f, q)} of ${c.face(f)}`],
  [re(`\\bbv${N}@${N}\\b`), (c, k, f) => `reactions[${k}] of ${c.face(f)}`],
  [re(`\\bface:${N}\\b`), (c, f) => c.face(f)],
  [re(`\\bpbv${N}@${NAME}:${N}\\b`), (c, q, n, g) => `reactions[${q}] of port '${n}' at ${c.at(g)}`],
  [re(`\\bpcap@${NAME}:${N}\\b`), (c, n, g) => `the capacitor of port '${n}' at ${c.at(g)}`],
  [re(`\\bport@${NAME}:${N}\\b`), (c, n, i) => `${c.sp(i)} in the outside phase of port '${n}'`],
  [re(`\\bpgate@${NAME}:${N}:${N}\\b`), (c, n, q, g) => `gate ${c.portPart(n, 'gates', q)} of port '${n}' at ${c.at(g)}`],
  [re(`\\bpsurf@${NAME}:${N}:${N}\\b`), (c, n, q, g) => `the level of surface species ${c.portPart(n, 'surface', q)} of port '${n}' at ${c.at(g)}`],
  [re(`\\bpsurf@${NAME}:${N}\\b`), (c, n, g) => `the surface of port '${n}' at ${c.at(g)}`],
  [re(`\\bpcov@${NAME}:${N}:${N}\\b`), (c, n, q, g) => `the coverage of surface species ${c.portPart(n, 'surface', q)} of port '${n}' at ${c.at(g)}`],
  [re(`\\bplink@${NAME}:${N}:${N}\\b`), (c, n, i, g) => `the link for ${c.sp(i)} of port '${n}' at ${c.at(g)}`],
  [re(`\\bport:${NAME}`), (c, n) => `port '${n}'`],
  [re(`\\bplate@${NAME}`), (c, n) => `the capacitor of ${c.terminal(n)}`],
  [re(`\\bclink@${SIDE}:${N}\\b`), (c, s, i) => `the link for ${c.sp(i)} at contact '${s}'`],
  [re(`\\bout@${SIDE}:${N}\\b`), (c, s, i) => `${c.sp(i)} in the outside phase of contact '${s}'`],
  [re(`\\bsource@${NAME}`), (c, n) => `the source of ${c.terminal(n)}`],
  [re(`\\bseries@${NAME}`), (c, n) => `the series resistance of ${c.terminal(n)}`],
  [re(`\\bV@${NAME}`), (c, n) => `the voltage of ${c.terminal(n)}`],
  [re(`\\bcontact:${SIDE}\\b`), (c, s) => `contact '${s}'`],
  [re(`\\blight@${NAME}:${N}\\b`), (c, n, g) => `light '${n}' at ${c.at(g)}`],
  [re(`\\blight:${NAME}`), (c, n) => (c.lightNamed(n) ? `light '${n}'` : `light:${n}`)],
  [re(`\\breaction:${N}@${N}\\b`), (c, k, r) => `bulkReactions[${k}] in ${c.region(Number(r))}`],
  [re(`\\brx${N}@${N}\\b`), (c, k, g) => `bulkReactions[${k}] at ${c.at(g)}`],
  [re(`\\bsegments:${N}\\b`), (c, r) => `the transport in ${c.region(Number(r))}`],
  [re(`\\bregion:${N}\\b`), (c, r) => c.region(Number(r))],
  [re(`\\bstat@${N}:${N}\\b`), (c, g, k) => `statistics[${k}] at ${c.at(g)}`],
  [re(`\\bfixed@${N}\\b`), (c, g) => `the fixed charge at ${c.at(g)}`],
  [re(`\\bvel@${N}\\b`), (c, g) => `the volume-averaged velocity ${c.span(g)}`],
  [re(`\\bcompress@${N}\\b`), (c, r) => `the compression of ${c.region(Number(r))} (Σ v̄c = 1 + ε)`],
  [re(`\\blam@${N}\\b`), (c, g) => `the closure's pressure at ${c.at(g)}`],
  [re(`\\bpres@${N}\\b`), (c, r) => `the pressure of ${c.region(Number(r))}`],
  [re(`\\badv@${N}:${N}\\b`), (c, g, i) => `what the volume flow carries of ${c.sp(i)} ${c.span(g)}`],
  [re(`\\bsg@${N}:${N}\\b`), (c, g, i) => `the flux of ${c.sp(i)} ${c.span(g)}`],
  [re(`\\bms@${N}:${N}\\b`), (c, g, i) => `the Maxwell–Stefan flux of ${c.sp(i)} ${c.span(g)}`],
  [re(`\\bms@${N}\\b`), (c, g) => `the Maxwell–Stefan fluxes ${c.span(g)}`],
  [re(`\\bmix@${N}:${N}\\b`), (c, g, i) => `the eddy mixing of ${c.sp(i)} ${c.span(g)}`],
  [re(`\\bmix@${N}\\b`), (c, g) => `the eddy mixing ${c.span(g)}`],
  [re(`\\bhop@${N}:${N}\\b`), (c, g, i) => `the hopping of ${c.sp(i)} ${c.span(g)}`],
  [re(`\\bohm@${N}\\b`), (c, g) => `the conduction ${c.span(g)}`],
  [re(`\\bdisp@${N}\\b`), (c, g) => `the displacement ${c.span(g)}`],
  [re(`\\bamount@${N}:${N}\\b`), (c, g, i) => `the amount of ${c.sp(i)} at ${c.at(g)}`],
  [re(`\\beta@${N}:${N}\\b`), (c, g, i) => `the level of ${c.sp(i)} at ${c.at(g)}`],
  [re(`\\bphi@${N}\\b`), (c, g) => `φ at ${c.at(g)}`],
];

// any internal key: a family prefix and '@' or ':' before an index or a name (prose such as
// "light: { … }" or "regions[0]" is not one)
export const RAW = /\b(?:face|faceN|faceD|faceC|diffuse|innerC|inner|adsorb|ads|plane|gate|link|surface|bv\d+|pbv\d+|pcap|pgate|psurf|pcov|fsurf|fcov|plink|clink|out|port|plate|source|series|V|light|rx\d+|stat|fixed|sg|ms|adv|vel|compress|lam|pres|mix|hop|ohm|disp|amount|eta|phi)@[\w+-]|\b(?:region|segments|face|contact|port|reaction):[\w]/;

// a node in words: x = 0.25 µm (node 5, region 'cell')
export function nodeWords(spec, g) { return context(spec).at(g); }
// the words for a region, a species and a terminal (readout.js's amounts' labels)
export function wording(spec) { const { region, sp, terminal, face, at } = context(spec); return { region, sp, terminal, face, at }; }

export function named(spec, text) {
  if (typeof text !== 'string' || !spec || !RAW.test(text)) return text;
  const c = context(spec);
  let out = text;
  for (const [pattern, words] of KEY_PATTERNS) {
    out = out.replace(pattern, (match, ...g) => {
      // (a key that runs on past where its pattern stopped, a name the grammar can't carry or a
      // family it doesn't know, is left raw, so RAW sees it, and the observer is told)
      const at = g.at(-2), str = g.at(-1), next = str.slice(at + match.length, at + match.length + 2);
      if (/^[:@][\w]|^[\w]/.test(next)) { sinks.refusal?.({ kind: 'misparse', text: `${match}${next}… in: ${text}` }); return match; }
      return words(c, ...g.slice(0, words.length - 1));
    });
  }
  return out;
}

// a verb's result, its reason and warnings named; the sink sees each
export function told(spec, result) {
  if (!result || typeof result !== 'object') return result;
  // (every verb's result carries warnings, [] where there are none: one channel, read the same way)
  let out = Array.isArray(result.warnings) ? result : { ...result, warnings: [] };
  if (typeof result.reason === 'string') {
    const reason = named(spec, result.reason);
    if (reason !== result.reason) out = { ...out, reason };
    sinks.refusal?.({ kind: 'reason', text: reason });
  }
  if (out.warnings.length) {
    const warnings = out.warnings.map((w) => ({ ...w, message: spots(named(spec, w.message)), ...(w.fix !== undefined && { fix: spots(named(spec, w.fix)) }), ...(w.detail !== undefined && { detail: named(spec, w.detail) }), ...(w.where !== undefined && { where: named(spec, w.where) }) }));
    out = { ...out, warnings };
    for (const w of warnings) sinks.refusal?.({ kind: 'warning', text: `${w.message}${w.fix ? ` | ${w.fix}` : ''}${w.detail ? ` | ${w.detail}` : ''}${w.where ? ` (${w.where})` : ''}` });
  }
  return out;
}

// an error thrown out of a verb or compile, its message named (the same object, so its class and
// stack stay); the sink sees it
export function namedError(spec, error) {
  if (error instanceof Error && typeof error.message === 'string') {
    const message = named(spec, error.message);
    if (message !== error.message) {
      error.message = message;
      if (typeof error.stack === 'string') error.stack = `${error.name}: ${message}\n${error.stack.split('\n').slice(1).join('\n')}`;
    }
    sinks.refusal?.({ kind: 'thrown', text: message });
  }
  return error;
}
