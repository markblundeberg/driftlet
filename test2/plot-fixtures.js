// Fixtures for the plot tests (test2/plot*.test.js): 1.x's silver cell and pn junction
// (test/plot.test.js) in 2.0's spelling, and readers of what an SVG level diagram says.
import { compile, units } from '../src2/index.js';
import { ohmic, half, semiconductor } from '../src2/kit.js';

export const silver = half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 });
// Two silver electrodes in AgNO₃, each face a Stern capacitance (zeroCharge 0.1 V) with the silver
// couple's Butler–Volmer kinetics; the right wire at V.
export const cellDef = (V = 0.2) => {
  const face = { capacitance: { C: 0.2, zeroCharge: 0.1 }, reactions: [{ ...silver, k0: 1e-3 }] };
  return {
    T: 298.15,
    species: [{ name: 'Ag+', z: 1, cRef: 1000 }, { name: 'NO3-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: {
      water: { epsr: 78.5, species: { 'Ag+': { D: 1.65e-9, mu0: 77.1e3 }, 'NO3-': { D: 1.9e-9, mu0: -111.3e3 } } },
      Ag: { conductor: { species: 'e-', conductivity: 6.3e7 } },
    },
    regions: [{ name: 'Ag1', material: 'Ag', length: 1e-6 }, { name: 'electrolyte', material: 'water', length: 10e-6, c0: { 'Ag+': 10, 'NO3-': 10 } }, { name: 'Ag2', material: 'Ag', length: 1e-6 }],
    interfaces: { 'Ag1|electrolyte': face, 'electrolyte|Ag2': face },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V }) },
    grid: { hmin: 0.1e-9, hmax: 100e-9, ratio: 1.15 },
  };
};
export const cell = (V) => compile(cellDef(V)).solve();

// A silicon n⁺p… junction, n 1e17 and p 1e16 cm⁻³, 1 µm each, the p side's wire at V.
export const ND = units.perCm3(1e17), NA = units.perCm3(1e16);
export const pnDef = (V = 0) => ({
  T: 300, library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: ND }, { name: 'p', material: 'Si', length: 1e-6, acceptors: NA }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(1), hmax: units.nm(20) },
});
export const pn = (V) => compile(pnDef(V)).solve();

// One hand-made trace, for levelChart alone.
export const one = (x, y, extra = {}) => ({
  x: Array.from(x), series: [{ id: 'a', label: 'a', kind: 'level', role: 'electron', slot: 0, y: Array.from(y), ...extra }],
  regions: [{ name: 'r', material: 'm', x0: x[0], x1: x[x.length - 1] }], faces: [],
});

// What an SVG says: its y and x tick labels with their pixel positions, the frame, the paths.
export const yTicks = (svg) => [...svg.matchAll(/<text x="50" y="([^"]*)" text-anchor="end"[^>]*>([^<]*)<\/text>/g)].map((m) => ({ px: +m[1] - 4, label: m[2] }));
export const xTicks = (svg) => [...svg.matchAll(/<text x="([^"]*)" y="[^"]*" text-anchor="middle" fill="var\(--driftlet-muted\)">([-\d.e]+)<\/text>/g)].map((m) => ({ px: +m[1], label: m[2] }));
export const frame = (svg) => {
  const m = svg.match(/<rect x="([^"]*)" y="([^"]*)" width="([^"]*)" height="([^"]*)" fill="none"/);
  return { x0: +m[1], y0: +m[2], x1: +m[1] + +m[3], y1: +m[2] + +m[4] };
};
export const ylabelOf = (svg) => svg.match(/rotate\(-90\)[^>]*>(.*?)<\/text>/)[1].replace(/<[^>]+>/g, '');
export const paths = (svg) => [...svg.matchAll(/<path d="([^"]*)" stroke="([^"]*)"([^>]*)>(?:<title>([^<]*)<\/title>)?/g)].map((m) => ({ d: m[1], stroke: m[2], rest: m[3], title: m[4] }));
// pixel → value on the y axis, read from its first and last tick labels; and its inverse
export const yRead = (svg) => {
  const t = yTicks(svg), [a, b] = [t[0], t[t.length - 1]];
  return (px) => +a.label + ((px - a.px) * (+b.label - +a.label)) / (b.px - a.px);
};
export const yMap = (svg) => {
  const t = yTicks(svg), [a, b] = [t[0], t[t.length - 1]];
  return (v) => a.px + ((v - +a.label) * (b.px - a.px)) / (+b.label - +a.label);
};
// x pixel → metres, from the frame and the x axis's first and last tick labels (in the axis's unit)
export const xRead = (svg) => {
  const t = xTicks(svg), [a, b] = [t[0], t[t.length - 1]], scale = { nm: 1e-9, 'µm': 1e-6, mm: 1e-3 }[svg.match(/>x \(([^)]+)\)</)[1]];
  return (px) => (+a.label + ((px - a.px) * (+b.label - +a.label)) / (b.px - a.px)) * scale;
};
// a path's points, [px, py], each move starting a new stretch
export const points = (d) => [...d.matchAll(/([ML])([-\d.]+) ([-\d.]+)/g)].map((m) => ({ move: m[1] === 'M', px: +m[2], py: +m[3] }));
