// Where a run first meets a condition (advance's until): each condition a reading, a terminal's V or its current,
// against a level. advance.js takes the steps; this says where a step met one.
//
// CONTRACT
//
// watcher(conditions, scales) watches readings handed to it as arrays, conditions[k]'s in [k]. A condition is
// { level, when }, when 'reaches' (the reading arrives at the level from the side it is on), 'below' or 'above' (the
// reading is there); scales[k] is what its reading is promised to, in its own unit.
//   begin(now, before)  the readings where steps begin (the call's start, or just after a jump, before the readings
//                       just before it) → the index of a condition met there, or −1. A reading that isn't a number is
//                       not known there (a current at a jump): its condition begins at the next step's end
//   ahead(step)         how far on, within 2.2 steps, the past readings say a condition will be met, or Infinity
//   judge(h, values, grain)  a step of h from the last commit that passed its own checks, the readings at its end →
//                       null: nothing met in it, commit it; { stop: k, rate }: condition k is met at its end, commit it
//                       and stop (rate: the reading's slope there); { again: s }: take the step over, s long
//   foreseen()          how far on the last steps' mean rate meets a condition, or Infinity
//   refused()           a step asked for by again didn't pass its own checks: the next that does, short of the moment, is
//                       taken as it is, to look on from there
//   commit(h, values)   the step is taken → the index of a condition that began at its end and is met there, or −1
//   corner()            the drive turns here: the readings before say nothing of those after
// Every answer is of states a step reached: a root between two of them is only where to step next. So a call stops
// on the numerical solution's own state, its reading within CLOSE of its scale of the level (or the two sides of it
// a clock's grain apart), and the steps up to there are those of the call without conditions, but for the last ones.
//
// A reading inside a step is read between its ends from the polynomial through the last few: it finds the crossing
// where the ends are on two sides, and a turn past the level where they are on one. A turn past it by less than a
// scale is within the error the steps are held to, and isn't looked into.
const CLOSE = 0.01;

// Newton's divided differences of points [{ s, y }] → the polynomial
function polynomial(points) {
  const n = points.length, a = points.map((p) => p.y);
  for (let j = 1; j < n; j++) for (let k = n - 1; k >= j; k--) a[k] = (a[k] - a[k - 1]) / (points[k].s - points[k - j].s);
  return (s) => { let v = a[n - 1]; for (let k = n - 2; k >= 0; k--) v = v * (s - points[k].s) + a[k]; return v; };
}
// f's root between lo, where it is positive, and hi, where it isn't
function bisect(f, lo, hi) {
  for (let k = 0; k < 60; k++) { const mid = lo + (hi - lo) / 2; if (f(mid) > 0) lo = mid; else hi = mid; }
  return hi;
}

export function watcher(conditions, scales) {
  const n = conditions.length;
  // side: the sign of (reading − level) while the condition isn't met, 0 where 'reaches' starts at its level and has
  // yet to leave it; slack: a start at the level, for 'below' and 'above', is met only once past it by a scale
  const side = new Float64Array(n), slack = new Float64Array(n);
  let past = [];   // the readings at the last commits, newest first: { s (from the newest, ≤ 0), v }
  let tried = [];  // this step's trials, by s
  let rounds = 0, width = Infinity, looked = false, full = 0, back = false;
  // (how far condition k is from being met: 0 or less is met)
  const left = (k, v) => (side[k] === 0 ? Infinity : side[k] * (v[k] - conditions[k].level) + slack[k]), unknown = new Uint8Array(n);
  const fit = (k, points) => polynomial(points.map(({ s, v }) => ({ s, y: left(k, v) })));
  const restart = () => { tried = []; rounds = 0; width = Infinity; looked = false; full = 0; back = false; };

  // condition k starts at reading v, was just before a jump → whether it is met there
  function start(k, v, was) {
    const { level, when } = conditions[k], d = v - level, at = Math.abs(d) <= scales[k];
    side[k] = 0; slack[k] = 0;
    unknown[k] = Number.isFinite(v) ? 0 : 1;
    if (unknown[k]) return false;
    if (when === 'reaches') {
      // (a jump that takes the reading across its level has reached it; one from the level, where the call before
      // stopped, has left it)
      const from = Math.abs(was - level) > scales[k] ? Math.sign(was - level) : 0;
      side[k] = from || (at ? 0 : Math.sign(d));
      return from !== 0 && from * d <= CLOSE * scales[k];
    }
    side[k] = when === 'below' ? 1 : -1;
    if (!at || side[k] * d <= -scales[k] / 2) return side[k] * d < 0;
    slack[k] = scales[k];
    return false;
  }
  function begin(now, before = null) {
    past = [{ s: 0, v: Float64Array.from(now) }];
    restart();
    let met = -1;
    for (let k = n - 1; k >= 0; k--) if (start(k, now[k], before ? before[k] : NaN)) met = k;
    return met;
  }

  function ahead(step) {
    if (past.length < 3) return Infinity;
    const far = 2.2 * step;
    let first = Infinity;
    for (let k = 0; k < n; k++) {
      if (side[k] === 0 || !(left(k, past[0].v) > 0)) continue;
      const f = fit(k, past), room = Math.min(far, first);
      for (let j = 1; j <= 12; j++) if (f((j * room) / 12) <= 0) { first = bisect(f, ((j - 1) * room) / 12, (j * room) / 12); break; }
    }
    return first;
  }

  function foreseen() {
    let first = Infinity;
    for (let k = 0; k < n && past.length > 1; k++) {
      const now = left(k, past[0].v), was = left(k, past.at(-1).v);
      if (now > 0 && was > now) first = Math.min(first, (now * -past.at(-1).s) / (was - now));
    }
    return first;
  }

  // condition k's crossing between two trials, by the polynomial through the nearest readings
  function crossing(k, lo, hi) {
    const inner = [past[0], ...tried].sort((a, b) => Math.min(Math.abs(a.s - lo), Math.abs(a.s - hi)) - Math.min(Math.abs(b.s - lo), Math.abs(b.s - hi)));
    const points = [...inner, ...past.slice(1)].slice(0, 5);
    return bisect(fit(k, points), lo, hi);
  }
  // where, in a step whose ends are on one side, condition k's reading turns past its level: the farthest past, or 0
  function turn(k, h) {
    const points = [...tried, ...past].slice(0, 4);
    if (points.length < 3) return 0;
    const f = fit(k, points);
    let least = -scales[k], at = 0;
    for (let j = 1; j < 32; j++) { const y = f((j * h) / 32); if (y < least) { least = y; at = (j * h) / 32; } }
    return at;
  }

  function judge(h, values, grain) {
    const trial = { s: h, v: Float64Array.from(values) };
    tried.push(trial);
    tried.sort((a, b) => a.s - b.s);
    rounds++;
    // (the shortest trial a condition was met in, and the longest before it)
    const meets = ({ v }) => conditions.findIndex((_, k) => left(k, v) <= 0), first = tried.findIndex((t) => meets(t) >= 0);
    const hi = first < 0 ? null : tried[first], lo = first < 0 ? null : first > 0 ? tried[first - 1].s : 0;
    const rate = (k) => { const f = polynomial([...tried, ...past].slice(0, 4).map(({ s, v }) => ({ s, y: v[k] }))), d = 1e-4 * h; return (f(h + d) - f(h - d)) / (2 * d); };
    if (back && meets(trial) < 0) return null;
    if (hi) {
      // (at the level: on it as near as asked, from either side; or what is left between the sides is the clock's)
      const near = rounds > 12 ? 1 : CLOSE;
      let best = Infinity, which = -1;
      for (let k = 0; k < n; k++) {
        if (!(left(k, hi.v) <= 0)) continue;
        const s = crossing(k, lo, hi.s);
        if (s < best) { best = s; which = k; }
      }
      const off = Math.abs(left(which, trial.v));
      if (off <= near * scales[which] || (trial === hi && hi.s - lo <= grain)) return { stop: which, rate: rate(which) };
      // (halved where the polynomial isn't closing in: a reading that jumps with the step's length)
      if (rounds > 3 && hi.s - lo > 0.5 * width) best = lo + (hi.s - lo) / 2;
      width = hi.s - lo;
      return { again: hi.s - lo <= 2 * grain ? hi.s : Math.min(hi.s - grain / 2, Math.max(lo + grain / 2, best)) };
    }
    // (looked into a turn and found it short of the level: the step as it was)
    if (looked) return full > h ? { again: full } : null;
    for (let k = 0; k < n; k++) {
      const s = side[k] !== 0 && left(k, past[0].v) > 0 ? turn(k, h) : 0;
      if (s > 2 * grain) { looked = true; full = h; return { again: s }; }
    }
    return null;
  }

  function commit(h, values) {
    past = [{ s: 0, v: Float64Array.from(values) }, ...past.slice(0, 2).map(({ s, v }) => ({ s: s - h, v }))];
    let met = -1;
    for (let k = n - 1; k >= 0; k--) {
      const d = values[k] - conditions[k].level;
      if (unknown[k]) { if (start(k, values[k], NaN)) met = k; past.length = 1; continue; }
      if (side[k] === 0 && Math.abs(d) > scales[k]) side[k] = Math.sign(d);
      if (slack[k] && side[k] * d > scales[k]) slack[k] = 0;
    }
    restart();
    return met;
  }
  const corner = () => { past.length = 1; };
  const refused = () => { back = true; };
  return { begin, ahead, foreseen, judge, refused, commit, corner };
}
