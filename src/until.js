// Where a run first meets a condition (advance's until): each condition a reading, a terminal's V or its current,
// against a level. advance.js takes the steps; this says where a step met one.
//
// CONTRACT
//
// watcher(conditions, scales) watches readings handed to it as arrays, conditions[k]'s in [k]. A condition is
// { of, terminal, level, when, anew }, when 'reaches' (the reading arrives at the level from the side it is on), 'below'
// or 'above' (the reading is there); anew: a reading a jump starts afresh (a current that isn't the drive's), where
// another's is carried through it; scales[k] is what its reading is promised to, in its own unit.
//   begin(now, memory)  the readings at the call's start, and what the call before knew (memory(), below; null for none)
//                       → the index of a condition met there, or −1. A reading that isn't a number is not known there: its
//                       condition begins at the next step's end
//   jumped(now)         the readings just after a jump of the drive → as begin
//   ahead(step)         how far on, within 2.2 steps, the past readings say a condition will be met, or Infinity
//   judge(h, values, grain, floors)  a step of h from the last commit that passed its own checks, the readings at its end, the
//                       clock's grain, and for each condition the shortest step its reading can be told from the drive's rounding in (null: any) →
//                       null: nothing met in it, commit it; { stop: k, rate }: condition k is met at its end, commit it
//                       and stop (rate: the reading's slope there); { again: s }: take the step over, s long
//   foreseen()          how far on the last steps' mean rate meets a condition, or Infinity
//   refused()           a step asked for by again didn't pass its own checks: the next that does, short of the moment, is
//                       taken as it is, to look on from there
//   commit(h, values)   the step is taken → the index of a condition that began at its end and is met there, or −1
//   corner()            the drive turns here: the readings before say nothing of those after
//   memory(stopped)     what the next call has to know, plain data for its state: each condition with the side it is
//                       watched from, whether it stands at its level (stopped: the call ends on a moment, and those met
//                       there do), and the last readings. A chain of calls is then one run: a call that merely ends near
//                       a level is still on its way there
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
  // side: the sign of (reading − level) while the condition isn't met, 0 where 'reaches' stands at its level and has
  // yet to leave it. slack: how far it may go, standing there, before it has left ('reaches'), or before it is met again
  // ('below' and 'above'); 0 once it has left
  const side = new Float64Array(n), slack = new Float64Array(n);
  let past = [];   // the readings at the last commits, newest first: { s (from the newest, ≤ 0), v }
  let tried = [];  // this step's trials, by s
  let rounds = 0, width = Infinity, looked = new Uint8Array(n), full = 0, back = false;
  // (how far condition k is from being met: 0 or less is met)
  const left = (k, v) => (side[k] === 0 ? Infinity : side[k] * (v[k] - conditions[k].level) + slack[k]), unknown = new Uint8Array(n);
  const fit = (k, points) => polynomial(points.map(({ s, v }) => ({ s, y: left(k, v) })));
  const restart = () => { tried = []; rounds = 0; width = Infinity; looked.fill(0); full = 0; back = false; };

  // condition k stands at its level, at most room from it
  function stand(k, d, room) {
    const { when } = conditions[k];
    slack[k] = room;
    side[k] = when === 'reaches' ? 0 : when === 'below' ? 1 : -1;
    if (when === 'reaches' && Math.abs(d) > room) { side[k] = Math.sign(d); slack[k] = 0; }
  }
  // condition k starts at reading v, nothing known of it before → whether it is met there
  function start(k, v) {
    const { level, when } = conditions[k], d = v - level;
    side[k] = 0; slack[k] = 0;
    unknown[k] = Number.isFinite(v) ? 0 : 1;
    if (unknown[k]) return false;
    // (at the level only as near as a run stops on one: short of it by more is on the way there)
    if (Math.abs(d) <= CLOSE * scales[k]) { stand(k, d, scales[k]); return false; }
    side[k] = when === 'reaches' ? Math.sign(d) : when === 'below' ? 1 : -1;
    return left(k, { [k]: v }) < 0;
  }
  const firstOf = (met) => { let first = -1; for (let k = n - 1; k >= 0; k--) if (met(k)) first = k; return first; };
  const same = (c, m) => m.of === c.of && m.terminal === c.terminal;
  function begin(now, memory = null) {
    past = [{ s: 0, v: Float64Array.from(now) }];
    restart();
    const own = conditions.map((c) => memory?.conditions?.find((m) => same(c, m) && m.level === c.level && m.when === c.when)), read = conditions.map((c) => (memory?.conditions ?? []).findIndex((m) => same(c, m)));
    if (read.every((j) => j >= 0)) for (const { s, v } of memory.past) if (s < 0) past.push({ s, v: Float64Array.from(read, (j) => v[j]) });
    return firstOf((k) => {
      const c = conditions[k], m = own[k] ?? memory?.conditions?.find((q) => same(c, q) && q.level === c.level && q.slack > 0);
      if (m?.side === null) return start(k, NaN);
      if (!m || !Number.isFinite(now[k])) return start(k, now[k]);
      unknown[k] = 0;
      if (m.slack > 0) stand(k, now[k] - c.level, Math.max(m.slack, scales[k])); else { side[k] = m.side; slack[k] = 0; }
      return left(k, now) <= 0;
    });
  }
  function jumped(now) {
    const was = past[0].v;
    past = [{ s: 0, v: Float64Array.from(now) }];
    restart();
    return firstOf((k) => {
      // (a jump that leaves a current where it was, another terminal's or the light's, is none of its own)
      if (unknown[k] || (conditions[k].anew && !(Math.abs(now[k] - was[k]) <= CLOSE * scales[k]))) return start(k, now[k]);
      const d = now[k] - conditions[k].level;
      // (taken across its level by the jump, it has reached it; from its level, it has left it)
      if (side[k] === 0) { stand(k, d, slack[k]); return false; }
      return conditions[k].when === 'reaches' ? left(k, now) <= CLOSE * scales[k] : left(k, now) < 0;
    });
  }
  function memory(stopped) {
    const v = past[0].v;
    const known = conditions.map(({ of, terminal, level, when }, k) => {
      if (stopped && !unknown[k] && side[k] !== 0 && left(k, v) <= CLOSE * scales[k]) stand(k, v[k] - level, scales[k]);
      return { of, terminal, level, when, side: unknown[k] ? null : side[k], slack: slack[k] };
    });
    return { conditions: known, past: past.map(({ s, v: values }) => ({ s, v: Float64Array.from(values) })) };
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
    if (side[k] === 0 || !(left(k, past[0].v) > 0)) return 0;
    const points = [...tried, ...past].slice(0, 4);
    if (points.length < 3) return 0;
    const f = fit(k, points);
    let least = -scales[k], at = 0;
    for (let j = 1; j < 32; j++) { const y = f((j * h) / 32); if (y < least) { least = y; at = (j * h) / 32; } }
    return at;
  }

  function judge(h, values, grain, floors = null) {
    const trial = { s: h, v: Float64Array.from(values) };
    tried.push(trial);
    tried.sort((a, b) => a.s - b.s);
    rounds++;
    // (the shortest trial a condition was met in, and the longest before it)
    const meets = ({ v }) => conditions.findIndex((_, k) => left(k, v) <= 0), first = tried.findIndex((t) => meets(t) >= 0);
    const hi = first < 0 ? null : tried[first], lo = first < 0 ? null : first > 0 ? tried[first - 1].s : 0;
    const floor = (k) => floors?.[k] ?? 0;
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
      // (another that turned past its level before that, and is back: looked into first)
      const s = look(best, grain, (k) => !(left(k, hi.v) <= 0));
      if (s) return { again: s };
      // (nothing shorter than the floor can be read: met there, it is as near as can be said)
      const least = floor(which), close = Math.abs(left(which, trial.v)) <= near * scales[which], narrow = h === hi.s && (hi.s - lo <= 2 * grain || h <= (1 + 1e-6) * least);
      if (close || narrow) return { stop: which, rate: rate(which) };
      // (halved where the polynomial isn't closing in: a reading that jumps with the step's length. One at the floor says whether it is there already)
      if (rounds > 3 && hi.s - lo > 0.5 * width) best = lo < (1 - 1e-6) * least ? least : lo + (hi.s - lo) / 2;
      width = hi.s - lo;
      if (best <= least && lo < (1 - 1e-6) * least) return { again: Math.min(least, hi.s) };
      const next = hi.s - lo <= 2 * grain ? hi.s : Math.min(hi.s - grain / 2, Math.max(lo + grain / 2, best));
      // (a reading that jumps within the clock's own resolution of the start: no step is shorter)
      return next > 0 ? { again: next } : h === hi.s ? { stop: which, rate: rate(which) } : { again: hi.s };
    }
    // (looked into a turn and found it short of the level: the step as it was)
    full = Math.max(full, h);
    const s = look(full, grain, () => true);
    if (s) return { again: s };
    return full > h ? { again: full } : null;
  }
  // where to look in the step, up to h, for a turn past its level of a condition not looked into yet, or 0
  function look(h, grain, of) {
    for (let k = 0; k < n; k++) {
      if (looked[k] || !of(k)) continue;
      const s = turn(k, h);
      if (s > 2 * grain) { looked[k] = 1; return s; }
    }
    return 0;
  }

  function commit(h, values) {
    past = [{ s: 0, v: Float64Array.from(values) }, ...past.slice(0, 2).map(({ s, v }) => ({ s: s - h, v }))];
    const anew = unknown.includes(1), met = firstOf((k) => {
      if (unknown[k]) return start(k, values[k]);
      const d = values[k] - conditions[k].level;
      if (side[k] === 0) { if (Math.abs(d) > slack[k]) stand(k, d, slack[k]); } else if (slack[k] && side[k] * d > scales[k]) slack[k] = 0;
      return false;
    });
    if (anew) past.length = 1;
    restart();
    return met;
  }
  const corner = () => { past.length = 1; };
  const refused = () => { back = true; };
  return { begin, jumped, ahead, foreseen, judge, refused, commit, corner, memory };
}
