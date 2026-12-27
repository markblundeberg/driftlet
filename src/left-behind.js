// What an edited length leaves behind. A port's window, a light's from and to, a cross-section and a region's profiles are written in device x, and
// an edit moves only what it names: a length alone moves the regions out from under them.
//
// CONTRACT
//
// placesGiven(def, before?, patch?) → each such place of a merged definition, by its '/'-path → { value, at }, at the regions' spans (m) when it was
// last given: by compile(), or by the edit that names it (patch) or gives it other numbers. before: the edited device's, which the rest keep, however
// many edits ago. Not among them: a pipette (a port whose current enters by conductances alone), which stands where it stands; and a region's c0,
// which a cold start alone reads (carry.c0 speaks of that).
// leftBehindWarnings(def, given) → 'definition.left-behind', one for each place that
//   - was at an end of its region (a light, of any), and no longer is, by a thousandth of its own width; or was inside a region that moved whole, its
//     length as it was, since another before it changed. Inside a region whose own length changed, it's a place of its own, and stays;
//   - holds a table that reads otherwise over the stretch a region stands on than where it stood, or that was still changing at the end of a region
//     that is now longer or shorter (one flat there goes on as it was). Not a cross-section where the device is as long as it was: a boundary moved in it.
// Named in the edit, at its old numbers too, a place is where the page wants it, and nothing is said.
import { isObj, isTable, valueAt } from './api-definition.js';
import { fig, figLength } from './plain-words.js';

const EDGE = 1e-6; // (of a region's length: at its end, but for rounding)
const CHANGED = 1e-3; // (of a table's range; of a cross-section itself, since a resistance goes by its inverse; of a window's width, or how far inside it stands)
const spansOf = (def) => { let x = 0; return new Map(def.regions.map(({ name, length }) => [name, [x, (x += length)]])); };
const tablesOf = (v) => (isTable(v) ? [v] : isObj(v) ? Object.values(v).flatMap(tablesOf) : []);
const injects = (p) => p.I !== undefined && !['reactions', 'capacitance', 'surface', 'bath'].some((k) => p[k]) && Object.values(p.species ?? {}).every((l) => l?.type === 'conductance');
const PROFILES = { fixedCharge: 'The fixed charge', donors: 'The doping', acceptors: 'The doping', grade: 'The grading' };
function placesIn(def) {
  const out = [], add = (path, v) => { if (tablesOf(v).length) out.push([path, v]); };
  for (const [name, p] of Object.entries(def.ports ?? {})) if (p.window && !injects(p)) out.push([`ports/${name}/window`, p.window]);
  for (const [name, lt] of Object.entries(def.light ?? {})) for (const k of ['from', 'to']) if (Number.isFinite(lt[k])) out.push([`light/${name}/${k}`, lt[k]]);
  add('geometry/area', def.geometry?.area);
  for (const reg of def.regions) for (const k of Object.keys(PROFILES)) add(`regions/${reg.name}/${k}`, reg[k]);
  return out;
}

export function placesGiven(def, before, patch = {}) {
  const at = spansOf(def), named = Object.keys(patch), same = (a, b) => JSON.stringify(a) === JSON.stringify(b);
  return new Map(placesIn(def).map(([path, value]) => {
    const was = named.some((p) => p === path || p.startsWith(`${path}/`)) ? undefined : before?.get(path);
    return [path, was && same(was.value, value) ? was : { value, at }];
  }));
}

// the ends of a region that [x0, x1] was at (null: no such edge), whether it has left one, and whether it stood inside one that moved whole
function ends([a, b], [c, d], [x0, x1]) {
  const at = [x0, x1].filter((u) => u !== null), size = at.length > 1 ? x1 - x0 : b - a, round = EDGE * (b - a), inside = Math.min(at[0] - a, b - at.at(-1));
  const near = (u, v, by = 0) => u !== null && Math.abs(u - v) <= Math.max(round, by), start = near(x0, a), end = near(x1, b), slack = CHANGED * size;
  return { start, end, left: (start && !near(x0, c, slack)) || (end && !near(x1, d, slack)), moved: inside > round && near(d - b, c - a) && !near(c, a, CHANGED * Math.max(size, inside)) };
}
const extent = (list) => list.reduce(([low, high], v) => [Math.min(low, v), Math.max(high, v)], [Infinity, -Infinity]);
// 'length': a table still changing at the end that moved; 'place': a region begun elsewhere, on another stretch of it. differ judges two values
function readsOtherwise(v, [a, b], [c, d], area) {
  const was = b - a, is = d - c, L = Math.min(was, is), e = EDGE * L, [low, high] = extent(v.values), range = high - low;
  const differ = (p, q) => Math.abs(p - q) > CHANGED * (area ? Math.max(p, q) : range), knots = (from, to, by = 0) => v.x.map((x) => x - by).filter((x) => x > from && x < to);
  if (Math.abs(is - was) > e) {
    const [from, to] = is > was ? [b - 0.1 * was, a + is] : [a + is + e, b - e], seen = [from, to, ...knots(from, to)].map((x) => valueAt(v, x));
    if (differ(...extent(seen))) return 'length';
  }
  return Math.abs(c - a) > e && [e, L - e, ...knots(e, L - e, a), ...knots(e, L - e, c)].some((s) => differ(valueAt(v, a + s), valueAt(v, c + s))) ? 'place' : null;
}
// two lengths, to as many digits as tell them apart
const apart = (p, q) => { let k = 2; while (k < 6 && figLength(p, k) === figLength(q, k)) k++; return [figLength(p, k), figLength(q, k)]; };

export function leftBehindWarnings(def, given) {
  const now = spansOf(def), x = (v) => fig(v, 12), out = [];
  const say = (path, at, region, off, message, fix) => out.push({
    code: 'definition.left-behind', where: path, region, off, message: `${message} This may be another device than the one meant.`,
    fix: `Give it in the same edit as the length: '${path}': ${fix} (where it is right as it stands, name it with its old numbers).`,
    detail: `${path} is in the device's x, and an edit moves only what it names: given when '${region}' was x = ${at.get(region).map(x).join(' to ')} m, which is now x = ${now.get(region).map(x).join(' to ')} m`,
  });
  for (const [path, { value, at }] of given) {
    const [head, name, key] = path.split('/'), kept = [...now.keys()].filter((r) => at.has(r));
    if (head === 'ports' || head === 'light') {
      const edges = head === 'ports' ? value : key === 'from' ? [value, null] : [null, value], width = edges[1] - edges[0];
      const where = (k) => kept.find((r) => (head === 'light' || r === def.ports[name].region) && ends(at.get(r), now.get(r), edges)[k]), it = head === 'light' ? `The light '${name}'` : `'${name}'`;
      const region = where('left'), moved = where('moved');
      if (region === undefined && moved === undefined) continue;
      if (region === undefined) {
        const by = now.get(moved)[0] - at.get(moved)[0], to = edges.filter((u) => u !== null).map((u) => x(u + by));
        say(path, at, moved, Math.abs(by), `${it} stayed where it was while '${moved}' moved ${figLength(Math.abs(by))}: a length was changed.`, head === 'light' ? to[0] : `[${to.join(', ')}]`);
        continue;
      }
      const [a, b] = now.get(region), { start, end } = ends(at.get(region), [a, b], edges), off = end ? Math.abs(b - edges[1]) : Math.abs(edges[0] - a);
      say(path, at, region, off, `${it} ${start && end ? 'filled' : `was at the ${end ? 'end' : 'start'} of`} '${region}', and is now ${figLength(off)} from ${start && end ? 'its end' : 'it'}: a length was changed, and it stayed where it was.`,
        head === 'light' ? x(end ? b : a) : `[${(start && end ? [a, b] : end ? [b - width, b] : [a, a + width]).map(x).join(', ')}]`);
      continue;
    }
    const area = head === 'geometry', long = (m) => [...m.values()].at(-1)[1];
    if (area && Math.abs(long(now) - long(at)) <= EDGE * long(at)) continue;
    const read = kept.filter((r) => area || r === name).map((r) => [r, tablesOf(value).map((v) => readsOtherwise(v, at.get(r), now.get(r), area)).find(Boolean)]);
    const [region, how] = read.find(([, h]) => h === 'length') ?? read.find(([, h]) => h) ?? [];
    if (!how) continue;
    const [a, b] = at.get(region), [c, d] = now.get(region), [was, is] = how === 'length' ? apart(b - a, d - c) : apart(a, c);
    say(path, at, region, how === 'length' ? Math.abs(d - c - (b - a)) : Math.abs(c - a), `${area ? 'The cross-section' : `${PROFILES[key]} of '${name}'`} is still the one given ${how === 'length' ? `for '${region}' ${was} long, which is now ${is}` : `where '${region}' began ${was} from the left end, which is now ${is}`}.`, key === 'grade' ? '{ species, epsr }' : '{ x, values }');
  }
  return out;
}
