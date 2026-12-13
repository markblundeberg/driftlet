// What a page shows a learner, a warning's message (warning-words.test.js) or a refusal's reason (refusal-words.test.js), held to
// its length, its words, a number where there is a size, and something its author can write.

// words of the solver's, or of its papers'
const SOLVER = /\b(Newton|residuals?|RT|rows?|contraction|contracted|islands?|Jacobian|BDF2?|matrix|Gauss|Shockley|Ramo|Scharfetter|Gummel|errorBound|levelTol|errorScale|currentAtol|doubles|tangent|Euler|Frumkin|cRef|ulps?|quadrature|eigen\w+|factori[sz]ation|truncation|node \d+|κ|ε|ζ|φ|μ°|μ̄)(?![\w'])/;
// what an author can write: an option, a field, a call, an argument
const WRITES = /\w+: [\w{['-]|\w+\([^)]*\)|r\.\w+|\bcold \(no from\)|a contact holding|(a smaller current|Solve or advance once|smaller voltage or current|narrower voltage range|maxStep|smaller rtol|change the drive in an advance|on a finer grid|to each x|the kit's ramp|\b(?:c0|mu0|statistics)\b|out of f\b)/;

export function problems(w, { unsized = false } = {}) {
  const out = [], words = w.message.trim().split(/\s+/).length;
  if (words > 50) out.push(`${words} words`);
  if (SOLVER.test(w.message)) out.push(`'${SOLVER.exec(w.message)[0]}' is the solver's`);
  if (!unsized && !w.note && !/\d/.test(w.message.replace(/[A-Z][a-z]?\d?[+-]|\b[A-Za-z]+\d+\b/g, ''))) out.push('no number');
  if (!w.note && !WRITES.test(w.message)) out.push('nothing an author can write');
  if (!(typeof w.detail === 'string' && w.detail.length > 0) || w.detail === w.message) out.push('no detail');
  if (!/^['A-Za-z]/.test(w.message) || !/[.!]$/.test(w.message)) out.push('not a sentence');
  return out;
}
