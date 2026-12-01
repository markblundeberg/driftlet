// The Fe³⁺/Fe²⁺ CV of test2/cv-fixtures.js recorded every millivolt, the reference for each landed
// current: step doubling (errorEstimate 'halves') at rtol 1e-6, three decades under the rtol the tests
// judge at (advance-milne.test.js, 1e-3), written as JSON { rtol, t, I } (the left terminal's current,
// A/m², 10 digits). Its own error, against the same sweep at rtol 1e-5: printed at the end.
// Run from the repository: node test2/fixtures/cv-ref.mjs > test2/fixtures/cv-ref.json (about 4 min)
import { advance } from '../../src2/advance.js';
import { compile } from '../../src2/compile.js';
import { solve } from '../../src2/steady.js';
import { cvCell, sweep } from '../cv-fixtures.js';

const nu = 0.1, m = compile(cvCell()), sw = sweep(nu), start = solve(m, null, { V: { left: sw.from } });
if (!start.ok) throw new Error(start.reason);
const run = (rtol) => {
  const r = advance(m, start.state, sw.drive, { t1: sw.period, breakpoints: sw.breakpoints, record: { every: 1e-3 / nu }, rtol });
  if (!r.ok) throw new Error(r.reason);
  return r.trace;
};
const ref = run(1e-6), check = run(1e-5), I = ref.terminals.left.current, J = check.terminals.left.current;
console.log(JSON.stringify({ rtol: 1e-6, t: ref.t, I: I.map((x) => Number(x.toPrecision(10))) }));
const peak = Math.max(...I.map(Math.abs));
console.error(`max |I(1e-6) − I(1e-5)| = ${Math.max(...I.map((x, k) => Math.abs(x - J[k]))).toExponential(3)} A/m², peak ${peak.toFixed(4)}`);
