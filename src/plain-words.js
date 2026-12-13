// A warning's two texts: message, which a page shows to a reader who can't check it, and detail, for whoever looks
// into it.
//
// CONTRACT
//
// A warning is { code, message, detail, where?, note?, …its numbers }. message: one or two plain sentences, what on
// the page may be wrong, with a size and a unit where the check has one, then what the page's author can write to
// change that; no word of the solver's. detail: the measure behind it, its thresholds and how it was read. note: true,
// where nothing a reader sees is wrong and nothing is asked of the author; a page may leave those out.
// fig(v, digits) → a number to that many digits, as code reads it (1e-6, 0.25, 2.9e6); figLength(m), figVolts(V) → a length, a voltage with its prefix.
// spots(text) → text with every node's words (names.js: 'x = 2 µm (node 5, region 'cell')') in a reader's: 'the left end
// of region 'cell'', or 'x = 2 µm in region 'cell''. Text without one is returned as it is.
// VISIBLE: the share of a reading past which a reader could see its error.
export const VISIBLE = 1e-2;

export function fig(v, digits = 2) {
  const x = Number(Number(v).toPrecision(digits)), a = Math.abs(x);
  return a !== 0 && (a < 1e-3 || a >= 1e6) ? x.toExponential().replace('+', '') : String(x);
}
export function figLength(x, digits = 2) {
  const a = Math.abs(Number(x.toPrecision(digits))), [s, u] = a === 0 || a >= 1 ? [1, 'm'] : a < 1e-6 ? [1e9, 'nm'] : a < 1e-3 ? [1e6, 'µm'] : [1e3, 'mm'];
  return `${fig(x * s, digits)} ${u}`;
}
// (a time in years past one)
export const YEAR = 3.15576e7;
export const figTime = (t) => (t > YEAR ? `about ${fig(t / YEAR)} years` : `about ${fig(t)} s`);
export function figVolts(v, digits = 2) { return Math.abs(v) < 1 ? `${fig(v * 1e3, digits)} mV` : `${fig(v, digits)} V`; }

const REGION = "region '[^']*'|regions\\[\\d+\\]";
const END = new RegExp(`x = [-\\d.e+]+ (?:nm|µm|mm|m) \\(node \\d+, (the (?:left|right) end of (?:${REGION}))\\)`, 'g');
const INSIDE = new RegExp(`(x = [-\\d.e+]+ (?:nm|µm|mm|m)) \\(node \\d+, (${REGION})\\)`, 'g');
export function spots(text) { return text.replace(END, '$1').replace(INSIDE, '$1 in $2'); }
