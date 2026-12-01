// A verb's options, checked by name (the groundwork review's finding 5: advance(…, { tol: 1e-8 })
// ran at the default rtol, impedance(…, { terminal: 'rigth' }) answered about 'right').
//
// CONTRACT
//
// optionsProblem(verb, options, known) → null, or the reason: options undefined or null is none; an
// object whose every own key is in known is none; otherwise the first key not in known, named with
// the nearest spelling known (1.x's renames first: tol → rtol, dtMax → maxStep, …; then the known key
// within an edit distance of 2, or one the key is a prefix or a stem of), and the list it takes.
// Controls (V, I, kind) are checked apart, by compile's checkControls. nearest(key, known) is that
// spelling alone (null where none is near), for the facade's own keys (api.js, api-definition.js);
// RENAMES, 1.x's renames, for the facade's numerics (a 1.x name before a near spelling).

export const RENAMES = {
  tol: 'rtol', relTol: 'rtol', tolerance: 'rtol', dtMax: 'maxStep', dt0: 'initialStep', dt: 'step', tEnd: 't1', tend: 't1', end: 't1',
  omega: 'omegas', frequencies: 'omegas (angular, rad/s: 2πf)', f: 'omegas (angular, rad/s: 2πf)', freqs: 'omegas (angular, rad/s: 2πf)', terminal: 'terminals',
  times: 'record: { at: [t, …] }', probes: 'record', maxSteps: 'maxAttempts',
};

function distance(a, b) {
  const d = Array.from({ length: a.length + 1 }, (_, i) => [i, ...new Array(b.length).fill(0)]);
  for (let j = 1; j <= b.length; j++) d[0][j] = j;
  for (let i = 1; i <= a.length; i++) {
    for (let j = 1; j <= b.length; j++) {
      d[i][j] = Math.min(d[i - 1][j] + 1, d[i][j - 1] + 1, d[i - 1][j - 1] + (a[i - 1] === b[j - 1] ? 0 : 1));
      if (i > 1 && j > 1 && a[i - 1] === b[j - 2] && a[i - 2] === b[j - 1]) d[i][j] = Math.min(d[i][j], d[i - 2][j - 2] + 1);
    }
  }
  return d[a.length][b.length];
}

export function nearest(key, known) {
  const r = RENAMES[key];
  if (r !== undefined && known.has(r.split(' ')[0].split(':')[0])) return r;
  let best = null, bestD = Infinity;
  for (const k of known) {
    const lk = k.toLowerCase(), lkey = key.toLowerCase();
    const d = lk.startsWith(lkey) || lkey.startsWith(lk) ? 1 : distance(lkey, lk);
    if (d < bestD) { best = k; bestD = d; }
  }
  if (bestD <= 2) return best;
  // (a misspelt 1.x name: tolerence → tolerance → rtol)
  for (const [old, now] of Object.entries(RENAMES)) if (distance(key.toLowerCase(), old.toLowerCase()) <= 2 && old.length > 3 && known.has(now.split(' ')[0].split(':')[0])) return now;
  return null;
}

export function optionsProblem(verb, options, known) {
  if (options === undefined || options === null) return null;
  if (typeof options !== 'object' || Array.isArray(options)) return `${verb}: options must be an object of named options, got ${Array.isArray(options) ? 'an array' : typeof options}`;
  for (const key of Object.keys(options)) {
    if (known.has(key)) continue;
    const near = nearest(key, known);
    return `${verb}: ${JSON.stringify(key)} is not an option${near ? `: did you mean ${near}?` : ''} (${verb} takes ${[...known].sort().join(', ')})`;
  }
  return null;
}
