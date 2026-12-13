// What a page shows a learner, a warning's message (warning-words.test.js) or a refusal's reason (refusal-words.test.js), held to
// its length, its words, and a number where there is a size; and its author's text, fix, held to have something to write.

// words of the solver's, or of its papers'
const SOLVER = /\b(Newton|residuals?|RT|rows?|contraction|contracted|islands?|Jacobian|BDF2?|matrix|Gauss|Shockley|Ramo|Scharfetter|Gummel|errorBound|levelTol|errorScale|currentAtol|doubles|tangent|Euler|Frumkin|cRef|ulps?|quadrature|eigen\w+|factori[sz]ation|truncation|node \d+|κ|ε|ζ|φ|μ°|μ̄)(?![\w'])/;
// what an author can write: an option, a field, a call, an argument
const WRITES = /\w+: [\w{['-]|\w+\([^)]*\)|r\.\w+|\bcold \(no from\)|\bpass from\b|a contact holding|(a smaller current|Solve or advance once|[sS]maller voltage or current|narrower voltage range|maxStep|smaller rtol|less salt|change the drive in an advance|on a finer grid|to each x|the kit's ramp|\b(?:c0|mu0|statistics|epsr)\b|out of f\b|frequencies above 0|advance, and see)/;
// code, and what is named only there: a backtick, a brace, a call, a path (contacts.left, species[0], region:2), an option with its value;
// an option's or a field's name; a grid's cells
const CODE = /[`{}]|\w\(\)|\b(?:dev|r|next|warning|info|state|numerics|record|units|grid|library|regions|region|interfaces|contacts|ports|materials|species|light|bulkReactions)(?:\.[A-Za-z]|\[|:\S)|\b[a-z]\w*: \[/;
const OPTIONS = /\b(?:hmin|hmax|hLeft|hRight|minCells|regrid|mu0T?|muRef|cRef|cMax|epsr|zeroCharge|capacitance: |k0|kf|rtol|atol|\w+Atol|maxStep|maxAttempts|budgetMs|from:|fixedCharge|c0|ocv|fermi-dirac|promise:|NaN)\b/;
const CELLS = /\b(?:grid )?cells\b(?!')|\bfirst cell\b/;

export function problems(w, { unsized = false } = {}) {
  const tag = ` (${w.code})`, coded = w.message.endsWith(tag), text = coded ? w.message.slice(0, -tag.length) : w.message, plain = text.replace(/(^|[\s(])'[^']+'(?=[\s.,:;)]|'s|$)/g, "$1''"), out = [], words = text.trim().split(/\s+/).length;
  if (!coded) out.push('its code is not at its end');
  if (words > 50) out.push(`${words} words`);
  for (const [what, re, where] of [["the solver's", SOLVER, text], ['code', CODE, plain], ["an option's name", OPTIONS, plain], ["the grid's cells", CELLS, plain]]) if (re.test(where)) out.push(`'${re.exec(where)[0]}' is ${what}`);
  if (!unsized && !w.note && !/\d/.test(text.replace(/[A-Z][a-z]?\d?[+-]|\b[A-Za-z]+\d+\b/g, ''))) out.push('no number');
  if (!w.note && w.fix === undefined) out.push('no fix');
  if (w.fix !== undefined && (typeof w.fix !== 'string' || !(w.note || WRITES.test(w.fix)))) out.push('nothing an author can write in its fix');
  if (w.fix !== undefined && (!/^["'A-Za-z]/.test(w.fix) || !/[.!]$/.test(w.fix) || /undefined|NaN(?! there| until)|\bnull\b(?! here)| {2}/.test(w.fix))) out.push('its fix is not a sentence');
  if (!(typeof w.detail === 'string' && w.detail.length > 0) || w.detail === w.message) out.push('no detail');
  if (!/^['A-Za-z]/.test(text) || !/[.!]$/.test(text)) out.push('not a sentence');
  return out;
}
