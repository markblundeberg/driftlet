// The differential oracle's adapter for this tree (tools/oracle/README.md, "Adapter"): it replays a
// 1.x scenario the way a page written for 2.0 would run it, through driftlet's public API alone
// (`compile` from 'driftlet'; nothing under src/ by path). What 2.0 builds is translated; what it
// doesn't stays a refusal, worded by 2.0 itself wherever 2.0 has a word for it.
//
// create(definition) translates a 1.x definition into the 2.0 definition a page could have written
// for the same device (to2, below: every rename docs/migration.md lists, and 1.x's implicit defaults
// written out where 2.0 asks for them), and compiles it; a DefinitionError is the constructor's refusal.
//
// call(device, kind, args) keeps 1.x's device-as-cursor on top of 2.0's values: the adapter holds the
// current 1.x definition, the compiled device, and the last good result (its state the cursor's).
//   solve(opts)    dev.solve({ from, …controls }) (cold where no state is held), each terminal named
//                  only where its 1.x drive differs from the drive the state holds; 1.x's options by
//                  their 2.0 names (tol → numerics.rtol, maxSteps → numerics.maxIterations, budgetMs;
//                  continuation dropped: 2.0 ramps by itself), anything else refused by 2.0;
//   solution()     the held result's readouts; before any state, 2.0 has none (dropped by design: the
//                  result says `dropped`, and compare files it apart);
//   set(patch)     1.x's patch semantics (redrive, ports by name, a drive or a typed link replaced
//                  whole), then: a drive alone, a control of the next calls; with no state held, the
//                  patched definition compiled afresh; else dev.regrid and/or dev.edit with '/'-paths
//                  by name, and the state carried, newDev.carry(state); a regridded steady state is
//                  solved again on its new grid where 1.x settles it (in the same set where it changes
//                  more, else at the next solve, step, advance, impedance or set);
//   step(dt)       dev.advance({ from, by: dt, step: dt, method: 'be' by default }), 1.x's step
//                  readout spreading a jump's impulse (r.impulses) over the step;
//   advance(t1)    dev.advance({ from, to: t1, … }) with 1.x's options by their 2.0 names (tol → rtol,
//                  dtMax → maxStep, dt0 → numerics.initialStep, maxSteps → numerics.maxAttempts),
//                  waveforms as controls; probes dropped (a trace, which the oracle doesn't compare);
//   impedance(f)   the steady state solved again at the held controls (1.x's), then
//                  dev.impedance({ from, terminal, f }); Z, and each frequency's roundoff;
//   stability()    dev.stability({ from: the held steady state, modes, shifts }) with 1.x's
//                  frequencies (Hz) as shifts { re: 0, im: 2πf }; refused without a steady state at
//                  the present drive, as 1.x refuses;
//   branch()       dev.branch({ from, terminal, to, stability, budgetMs, numerics: { maxSteps, step } }),
//                  each point's state read by a solve from it where 1.x asked for solutions.
// After a refused call that would have changed 1.x's device (a set, a step, an advance), the rest of
// the scenario is "not run", so no later call compares two different devices.
// Every result carries 2.0's warnings ({ code, message, where }), context { temperature,
// currentArea }, and the checks the comparison and self-check read, all from public readouts.
import { compile } from 'driftlet';

const F = 96485.33212, EPS0 = 8.8541878128e-12;
const WHOLE = Symbol.for('driftlet.whole');
const isObj = (v) => v !== null && typeof v === 'object' && !Array.isArray(v) && !ArrayBuffer.isView(v);
const isWave = (v) => isObj(v) && Array.isArray(v.t) && Array.isArray(v.values);
const json = (v) => JSON.stringify(v, (k, x) => (ArrayBuffer.isView(x) ? Array.from(x) : x));
const same = (a, b) => json(a) === json(b);
// a key set as the object's own ('__proto__', a species' name in 1.x's tests, would set the prototype)
const put = (o, k, v) => (k === '__proto__' ? Object.defineProperty(o, k, { value: v, enumerable: true, writable: true, configurable: true }) : (o[k] = v));
function copy(v) {
  if (Array.isArray(v)) return v.map(copy);
  if (ArrayBuffer.isView(v)) return v.slice();
  if (!isObj(v)) return v;
  const out = {};
  for (const [k, x] of Object.entries(v)) put(out, k, copy(x));
  if (v[WHOLE]) Object.defineProperty(out, WHOLE, { value: true });
  return out;
}

// --- 1.x's set(): its merge (src/merge.js at v1.26.0) and the drive and link rules of Device.set()
function merge(base, patch) {
  if (!isObj(base) || !isObj(patch)) return patch;
  const out = { ...base };
  for (const [k, v] of Object.entries(patch)) put(out, k, isObj(v) && Object.hasOwn(base, k) && isObj(base[k]) && !v[WHOLE] ? merge(base[k], v) : v);
  return out;
}
const keepWhole = (from, to) => (from[WHOLE] ? Object.defineProperty(to, WHOLE, { value: true }) : to);
const redrive = (c) => (isObj(c) ? ('I' in c && !('V' in c) ? keepWhole(c, { ...c, V: undefined, ...('R' in c ? {} : { R: undefined }) }) : 'V' in c && !('I' in c) ? keepWhole(c, { ...c, I: undefined }) : c) : c);
class OneX extends Error {}
function patched(def, patch) {
  for (const side of ['left', 'right']) {
    const c = patch?.contacts?.[side];
    if (c && typeof c === 'object') patch = { ...patch, contacts: { ...patch.contacts, [side]: redrive(c) } };
  }
  const ports = patch?.ports;
  if (ports !== undefined && !Array.isArray(ports)) {
    if (ports === null || typeof ports !== 'object') throw new OneX('set: ports must be an array (replacing them all) or an object of patches by port name');
    const old = def.ports ?? [];
    for (const name of Object.keys(ports)) {
      if (!old.some((p, k) => (p.name ?? `ports[${k}]`) === name)) throw new OneX(`set: ports.${name}: no port named '${name}'`);
    }
    patch = { ...patch, ports: old.map((p, k) => {
      const q = ports[p.name ?? `ports[${k}]`];
      if (q === undefined) return p;
      const m = merge(p, redrive(q));
      for (const key of ['V', 'I']) if (q[key] !== undefined) m[key] = q[key];
      for (const [name, link] of Object.entries(q.species ?? {})) if (link && typeof link === 'object' && 'type' in link) m.species = { ...m.species, [name]: link };
      return m;
    }) };
  }
  const out = copy(merge(def, patch));
  for (const side of ['left', 'right']) {
    const c = patch?.contacts?.[side];
    if (c && typeof c === 'object') for (const key of ['V', 'I']) if (c[key] !== undefined) out.contacts[side][key] = copy(c[key]);
    for (const [name, link] of Object.entries(c?.species ?? {})) if (link && typeof link === 'object' && 'type' in link) out.contacts[side].species[name] = copy(link);
    if (c?.phi && typeof c.phi === 'object' && 'type' in c.phi) out.contacts[side].phi = copy(c.phi);
  }
  return out;
}

// --- a waveform's value at t (piecewise linear, constant beyond its ends, or periodic with period
// t_last − t_0 where repeat; at a step, two knots at one time, the value after it), as both versions read it
function waveAt(w, t) {
  const ts = w.t, vs = w.values, n = ts.length;
  if (!n) return NaN;
  if (w.repeat && n > 1 && ts[n - 1] > ts[0] && t > ts[n - 1]) t = ts[0] + ((t - ts[0]) % (ts[n - 1] - ts[0]));
  if (t < ts[0]) return vs[0];
  for (let k = n - 1; k >= 0; k--) {
    if (ts[k] <= t) {
      if (k === n - 1 || ts[k + 1] === ts[k]) return vs[k];
      return vs[k] + (vs[k + 1] - vs[k]) * (t - ts[k]) / (ts[k + 1] - ts[k]);
    }
  }
  return vs[n - 1];
}

// --- the 1.x definition → the 2.0 definition a page could have written (docs/migration.md, "Every
// 1.x spelling", "The definition"), and each terminal's drive.
const DEFAULT_T = 298.15; // (1.x's default; 2.0 asks for it)
function regionNames(def1) {
  const regions = Array.isArray(def1.regions) ? def1.regions : [];
  const taken = new Set(regions.map((r) => r?.name).filter((n) => typeof n === 'string'));
  const seen = new Set();
  return regions.map((r, k) => {
    // (1.x took two regions of one name, read by index; 2.0 keys faces, ports and edits by name)
    // (a name 1.x refused, not a string, is passed on for 2.0 to refuse too)
    if (r?.name !== undefined && typeof r.name !== 'string') return r.name;
    if (typeof r?.name === 'string' && !seen.has(r.name)) { seen.add(r.name); return r.name; }
    let name = typeof r?.name === 'string' ? `${r.name}#${k}` : `region${k}`;
    while (taken.has(name)) name += '_';
    taken.add(name);
    return name;
  });
}
const portName = (p, k) => p?.name ?? `ports[${k}]`;

// a φ law and its alignment, in 2.0's spelling (contacts and faces alike)
function phiOf(src, out, { face = false } = {}) {
  const raw = src.phi, type = typeof raw === 'string' ? raw : raw?.type;
  if (type === 'neutral') out.phi = 'uncharged';
  else if (type === 'capacitive' && isObj(raw)) {
    const { type: _t, ...rest } = raw;
    delete out.phi;
    out.capacitance = { ...rest, ...(src.zeroCharge !== undefined && { zeroCharge: src.zeroCharge }) };
    delete out.zeroCharge;
  } else if (type === 'pinned' && !face && src.zeroCharge !== undefined) {
    const { type: _t, ...rest } = isObj(raw) ? raw : {};
    out.phi = { type: 'pinned', ...rest, zeroCharge: src.zeroCharge };
    delete out.zeroCharge;
  }
}

// 1.x's bath: no reference read V as the bath's φ ('phi' in 2.0); the electrode a check of what the
// offset already says; each species of the end material it left out that moves was sealed in
// silently, which 2.0 asks to be said (sealed)
function bath2(b, endMaterial, def1, { port = false } = {}) {
  if (!isObj(b)) return b;
  const { electrode: _e, ...out } = b;
  if (out.reference === undefined && out.offset === undefined) out.reference = 'phi';
  const end = def1.materials?.[endMaterial];
  if (!port && isObj(end?.species) && isObj(out.c) && out.material === undefined && out.sealed === undefined) {
    const sealed = Object.keys(end.species).filter((n) => out.c[n] === undefined && (end.maxwellStefan !== undefined || end.species[n]?.D !== 0));
    if (sealed.length) out.sealed = sealed;
  }
  return out;
}

// a face reaction by sides, { left: { 'Li+': -1 }, right: { 'Li+': 1 } }, as an equation with labels
function sidesToEquation(rx) {
  if (!isObj(rx) || (!isObj(rx.left) && !isObj(rx.right)) || rx.equation !== undefined || rx.nu !== undefined) return rx;
  const { left, right, ...rest } = rx;
  const fixed = new Set(Object.keys(rx.fixed ?? {}));
  const terms = [];
  for (const [side, part] of [['left', left], ['right', right]]) {
    for (const [name, nu] of Object.entries(part ?? {})) terms.push({ label: fixed.has(name) ? name : `${name}(${side})`, nu });
  }
  const write = (list) => list.map(({ label, nu }) => (Math.abs(nu) === 1 ? label : `${Math.abs(nu)} ${label}`)).join(' + ') || '0';
  return { equation: `${write(terms.filter((t) => t.nu < 0))} = ${write(terms.filter((t) => t.nu > 0))}`, ...rest };
}

function terminalDrive(src) {
  const d = {};
  for (const k of ['V', 'I', 'R']) if (src?.[k] !== undefined) d[k] = src[k];
  return d;
}

export function to2(def1) {
  if (!isObj(def1)) return { def2: def1, drives: {}, names: [] };
  const def = copy(def1), out = { ...def };
  const names = regionNames(def);
  const drives = {}, defaults = [];
  if (out.T === undefined || out.T === null) out.T = DEFAULT_T;
  if (Array.isArray(def.regions)) {
    out.regions = def.regions.map((r, k) => {
      if (!isObj(r)) return r;
      const g = { ...r, name: names[k] };
      if (isObj(r.grade) && r.grade.species === undefined) {
        const { epsr, ...sp } = r.grade;
        g.grade = { ...(Object.keys(sp).length && { species: sp }), ...(epsr !== undefined && { epsr }) };
      }
      return g;
    });
  }
  const mat = (k) => def.materials?.[def.regions?.[k]?.material];
  const face = (f, right, k) => {
    if (!isObj(f) && f !== undefined && f !== null) return f;
    const g = { ...(f ?? {}) };
    phiOf(g, g, { face: true });
    // 1.x's default at a conductor's face where the other side has no field (ε = 0, or no φ): its
    // bare face, 'neutral', which is 2.0's 'uncharged' (docs/migration.md, a metal's face); 2.0 asks
    // for it by name, so a page porting the device writes it out
    const L = mat(k), R = mat(k + 1);
    if (g.phi === undefined && g.capacitance === undefined && L && R && (L.conductor !== undefined) !== (R.conductor !== undefined)) {
      const other = L.conductor !== undefined ? R : L;
      if (!(other.epsr > 0)) { g.phi = 'uncharged'; defaults.push(`interfaces[${k}].phi: 'uncharged' (1.x's bare face)`); }
    }
    if (Array.isArray(g.reactions)) g.reactions = g.reactions.map(sidesToEquation);
    // 1.x's gates read φ_right − φ_left, the membrane's own drop: inside the right side, 2.0's 'membrane'
    if (g.gates !== undefined && g.gating === undefined && right !== undefined) g.gating = { inside: right, voltage: 'membrane' };
    return g;
  };
  const nFaces = Math.max(0, (def.regions?.length ?? 1) - 1);
  if (isObj(def.interfaces)) {
    // (1.x read only the array; the slice-era fixtures key faces 'A|B' already)
    out.interfaces = Object.fromEntries(Object.entries(def.interfaces).map(([key, f]) => [key, face(f, key.split('|')[1]?.trim(), names.indexOf(key.split('|')[0]?.trim()))]));
  } else if (Array.isArray(def.interfaces) || nFaces > 0) {
    const faces = Array.from({ length: Math.max(nFaces, def.interfaces?.length ?? 0) }, (_, k) => def.interfaces?.[k]);
    const mapped = faces.map((f, k) => face(f, names[k + 1], k));
    if (def.interfaces !== undefined || mapped.some((f) => isObj(f) && Object.keys(f).length)) out.interfaces = mapped.map((f) => f ?? {});
  }
  if (isObj(def.contacts)) {
    out.contacts = {};
    for (const [side, c] of Object.entries(def.contacts)) {
      if (!isObj(c)) { out.contacts[side] = c; continue; }
      const g = { ...c };
      drives[side] = terminalDrive(c);
      for (const k of ['V', 'I']) if (isWave(c[k])) g[k] = waveAt(c[k], 0);
      phiOf(c, g);
      // (1.x's 'neutral' at a conductor's end: a metal has no φ to hold there, and 2.0 takes none)
      const endMat = def.materials?.[def.regions?.[side === 'left' ? 0 : (def.regions?.length ?? 1) - 1]?.material];
      if (endMat?.conductor !== undefined && g.phi === 'uncharged') delete g.phi;
      if (c.bath !== undefined) g.bath = bath2(c.bath, def.regions?.[side === 'left' ? 0 : def.regions.length - 1]?.material, def);
      out.contacts[side] = g;
    }
  }
  if (Array.isArray(def.ports)) {
    out.ports = {};
    def.ports.forEach((p, k) => {
      const name = portName(p, k);
      if (!isObj(p)) { out.ports[name] = p; return; }
      const { name: _n, from, to, ...g } = p;
      drives[name] = terminalDrive(p);
      for (const key of ['V', 'I']) if (isWave(p[key])) g[key] = waveAt(p[key], 0);
      const r = typeof p.region === 'number' ? p.region : names.indexOf(p.region);
      if (typeof p.region === 'number' && names[r] !== undefined) g.region = names[r];
      if ((from !== undefined || to !== undefined) && r >= 0 && Array.isArray(def.regions)) {
        const x0 = def.regions.slice(0, r).reduce((s, reg) => s + (reg?.length ?? 0), 0);
        g.window = [x0 + (from ?? 0), x0 + (to ?? def.regions[r]?.length)];
      }
      if (isObj(p.capacitance) && p.capacitance.zeroCharge === undefined) g.capacitance = { ...p.capacitance, zeroCharge: 0 }; // (1.x's default)
      if (p.bath !== undefined) g.bath = bath2(p.bath, def.regions?.[r]?.material, def, { port: true });
      out.ports[name] = g;
    });
  }
  return { def2: out, drives, names, defaults };
}

// --- the controls a call names: each terminal whose 1.x drive differs from the drive its state holds
const plainDrive = (d, t) => Object.fromEntries(Object.entries(d).map(([k, v]) => [k, isWave(v) ? waveAt(v, t) : v]));
function controlsFor(device, t, { waves = false } = {}) {
  const controls = {};
  const put = (kind, name, v) => { (controls[kind] ??= {})[name] = v; };
  for (const [name, want] of Object.entries(device.drives)) {
    const hasWave = Object.values(want).some(isWave);
    const now = plainDrive(want, t), was = device.held[name] ?? {};
    if (!(waves && hasWave) && same(now, was)) continue;
    const use = waves ? want : now;
    if (use.I !== undefined) put('I', name, use.I);
    else {
      put('V', name, use.V ?? 0);
      if (use.R !== undefined) put('R', name, use.R);
      else if (was.R !== undefined && was.R !== 0) put('R', name, 0);
    }
  }
  return controls;
}
const heldAfter = (device, t) => Object.fromEntries(Object.entries(device.drives).map(([name, d]) => [name, plainDrive(d, t)]));

// --- readouts and the scales the comparison reads (README, "Adapter"), from public readouts alone
function nodeVolumes(x, region) {
  const n = x.length, vol = new Float64Array(n);
  for (let g = 0; g < n; g++) {
    if (g > 0 && region[g - 1] === region[g]) vol[g] += (x[g] - x[g - 1]) / 2;
    if (g + 1 < n && region[g + 1] === region[g]) vol[g] += (x[g + 1] - x[g]) / 2;
  }
  return vol;
}
const abs = (v) => (Number.isFinite(v) ? Math.abs(v) : 0);
function scales(device, r) {
  const def = device.dev.definition, z = new Map(r.species.map((s) => [s.name, s.z]));
  const x = r.x, region = r.region, n = x.length;
  const terminalGross = {};
  for (const [name, t] of Object.entries(r.terminals)) {
    let g = 0;
    for (const [sp, flux] of Object.entries(t.supply ?? {})) g += abs((z.get(sp) ?? 0) * F * flux);
    terminalGross[name] = g;
  }
  const grossCurrent = Object.values(terminalGross).reduce((a, b) => a + b, 0);
  // what the charged species could carry, |z|F·D·c_max/L at its largest over the regions outside metals
  let naturalCurrent = 0;
  def.regions.forEach((reg, k) => {
    const mat = def.materials?.[reg.material];
    if (!mat || mat.conductor !== undefined) return;
    for (const [sp, data] of Object.entries(mat.species ?? {})) {
      const zi = z.get(sp) ?? 0, c = r.c[sp];
      let D = data?.D ?? 0;
      const grade = reg.grade?.species?.[sp]?.D;
      if (isObj(grade) && Array.isArray(grade.values)) D = Math.max(...grade.values);
      if (!zi || !(D > 0) || !c) continue;
      let cmax = 0;
      for (let g = 0; g < n; g++) if (region[g] === k && Number.isFinite(c[g])) cmax = Math.max(cmax, c[g]);
      naturalCurrent = Math.max(naturalCurrent, Math.abs(zi) * F * D * cmax / reg.length);
    }
  });
  // the stored charges a net charge or a transient current is a difference of
  const vol = nodeVolumes(x, region);
  let chargeScale = 0;
  for (const [sp, c] of Object.entries(r.c)) {
    const zi = Math.abs(z.get(sp) ?? 0);
    if (zi) for (let g = 0; g < n; g++) chargeScale += zi * F * vol[g] * abs(c[g]);
  }
  for (let g = 0; g + 1 < n; g++) {
    const h = x[g + 1] - x[g];
    if (!(h > 0) || region[g] !== region[g + 1]) continue;
    const epsr = def.materials?.[def.regions[region[g]]?.material]?.epsr ?? 0;
    chargeScale += epsr * EPS0 * (abs(r.phi[g]) + abs(r.phi[g + 1])) / h;
  }
  for (const name of Object.keys(r.interfaces ?? {})) {
    let face;
    try { face = r.interfaces[name]; } catch { continue; }
    for (const k of ['displacement', 'sheetCharge']) { try { chargeScale += abs(face[k]); } catch { /* a readout this face lacks */ } }
    try { for (const d of Object.values(face.diffuse ?? {})) chargeScale += abs(d?.charge); } catch { /* none */ }
  }
  for (const t of Object.values(r.terminals)) chargeScale += abs(t.charge);
  return { grossCurrent, terminalGross, naturalCurrent, chargeScale };
}

// The default adapter's sufficient condition for equilibrium, on public facts: no ports, light,
// reactions or advection, both contacts held at one voltage with no current drive, and each species'
// stretch (regions where it is present and moves, joined by faces that pass it in equilibrium) flat,
// unless it reaches both contacts and the two hold it differently.
function equilibrium(device, r) {
  const def = device.dev.definition, d1 = device.def;
  if (Object.keys(def.ports ?? {}).length || Object.keys(def.light ?? {}).length || (def.bulkReactions ?? []).length) return false;
  if (def.regions.some((g) => g.velocity !== undefined)) return false;
  const faces = Array.isArray(def.interfaces) ? def.interfaces : Object.values(def.interfaces ?? {});
  if (faces.some((f) => f?.reactions?.length || f?.surface !== undefined)) return false;
  const L = device.drives.left ?? {}, R = device.drives.right ?? {};
  if (L.I !== undefined || R.I !== undefined || [...Object.values(L), ...Object.values(R)].some(isWave)) return false;
  if ((L.V ?? 0) !== (R.V ?? 0)) return false;
  const strip = (c) => { const { V: _v, I: _i, R: _r, ...rest } = c ?? {}; return rest; };
  const ends = same(strip(d1.contacts?.left), strip(d1.contacts?.right));
  const faceAt = (k) => (Array.isArray(def.interfaces) ? def.interfaces[k] : def.interfaces?.[`${def.regions[k].name}|${def.regions[k + 1].name}`]);
  const conductor = (k) => def.materials?.[def.regions[k].material]?.conductor !== undefined;
  const out = [];
  for (const { name } of r.species) {
    const moves = (j) => { const s = def.materials?.[def.regions[j].material]?.species?.[name]; return s !== undefined && (s.D ?? 0) > 0; };
    // (a stretch with a graded region is left out: one bath composition is two levels at its two ends, through the grade)
    const graded = (a, b) => def.regions.slice(a, b + 1).some((g) => g.grade?.species?.[name] !== undefined);
    let k = 0;
    while (k < def.regions.length) {
      if (!moves(k)) { k++; continue; }
      const k0 = k;
      while (k + 1 < def.regions.length && moves(k + 1) && !conductor(k) && !conductor(k + 1)) {
        const link = faceAt(k)?.species?.[name];
        if (link !== undefined && link !== 'equilibrium' && !(isObj(link) && link.type === 'equilibrium')) break;
        k++;
      }
      // (a rate link, a permeability or conductance, passes the species between two stretches: flat
      // each only where nothing drives it across, so only where the two contacts hold it alike)
      const rated = faces.some((f) => { const l = f?.species?.[name]; return l !== undefined && l !== 'blocked' && l !== 'equilibrium' && !(isObj(l) && (l.type === 'equilibrium' || l.type === 'blocked')); });
      if (!graded(k0, k) && !(rated && !ends) && !(k0 === 0 && k === def.regions.length - 1 && !ends)) {
        let from = -1, to = -1;
        for (let g = 0; g < r.region.length; g++) if (r.region[g] >= k0 && r.region[g] <= k) { if (from < 0) from = g; to = g; }
        if (from >= 0 && to > from) out.push({ species: name, from, to });
      }
      k++;
    }
  }
  return out;
}

function warningsOf(r) {
  try { return (r.warnings ?? []).map((w) => ({ code: w.code, message: w.message, ...(w.where !== undefined && { where: w.where }) })); } catch { return []; }
}
const context = (device) => ({ temperature: device.dev.definition.T, currentArea: 1 });

function stateOf(r, { steady, done } = {}) {
  const terminals = Object.fromEntries(Object.entries(r.terminals).map(([k, t]) => [k, { V: t.V, current: t.current }]));
  return {
    x: r.x, region: r.region, phi: r.phi, mu: r.mu, time: r.time, steady,
    ...(done !== undefined && { done }),
    terminalVoltage: terminals.right && terminals.left ? terminals.right.V - terminals.left.V : NaN,
    terminals,
  };
}

// 2.0 doesn't read out 1.x's net charge or its per-stretch conservation ledger (r.amounts is its own
// book, kept in checks for the self-check): compare leaves those two fields out (README, "Adapter").
const UNREAD = ['state.charge', 'state.conservation', 'points.state.charge', 'points.state.conservation'];
function amountsOf(r) {
  try { return r.amounts.map(({ label, amount, closed }) => ({ label, amount, closed })); } catch { return null; }
}

function readout(device, r, { steady, done, transient = false, dt, startAmounts } = {}) {
  let amounts = amountsOf(r) ?? [];
  if (startAmounts) amounts = amounts.map((a) => ({ ...a, reference: startAmounts.find((b) => b.label === a.label)?.amount }));
  return {
    status: 'ok', warnings: warningsOf(r), context: context(device), unread: UNREAD,
    data: { state: stateOf(r, { steady, done }) },
    checks: { ...scales(device, r), equilibrium: steady && equilibrium(device, r), transient, ...(transient && dt > 0 && { dt }), amounts },
  };
}

const refused = (message, extra = {}) => ({ status: 'refused', message, warnings: [], ...extra });
const failed = (r, prefix = '') => refused(`${prefix}${r.reason}`, { warnings: warningsOf(r) });
const steadyHeld = (device) => !device.unsettled && device.cur?.state?.status === 'steady' && same(device.held, heldAfter(device, device.time));

// --- the calls
// A voltage 1.x took on a terminal that drives nothing (nothing passes it), or on the only terminal
// anything passes (its V a gauge, its current 0): 2.0 refuses it, naming the terminal and the remedy, V
// left out; a page follows the message. The terminals so stripped are kept (device.stripped): at the
// gauge's terminal 1.x's levels sit at its V, 2.0's at 0.
const STRIP = [/^contacts\.(left|right)\.V: nothing passes this contact/, /^(?:contacts\.(left|right)|ports\.(.+?)): a voltage \(V\) at the only terminal anything passes/];
function compileFollowing(def2, drives, stripped = []) {
  for (;;) {
    try {
      return compile(def2);
    } catch (error) {
      const m = error?.name === 'DefinitionError' && STRIP.map((re) => re.exec(error.message)).find(Boolean);
      const name = m && (m[1] ?? m[2]);
      if (!name || stripped.includes(name)) throw error;
      const t = name === 'left' || name === 'right' ? def2.contacts?.[name] : def2.ports?.[name];
      if (!t || t.V === undefined) throw error;
      delete t.V;
      drives[name] = {};
      stripped.push(name);
    }
  }
}

export function create(definition) {
  const { def2, drives } = to2(definition), stripped = [];
  const dev = compileFollowing(def2, drives, stripped);
  return { def: definition, dev, drives, stripped, held: heldAfter({ drives }, 0), cur: null, time: 0 };
}

// A drive (a V, I or waveform) on a terminal nothing passes, or on the only terminal anything passes,
// moves nothing but a gauge: 2.0 refuses it by name, and a page leaves it out (as create() does a V
// there). The terminal joins device.stripped, its drive dropped from this call on.
const UNDRIVEN = /^(?:solve|advance): [VIR]\.(.+?): (?:nothing passes it|it is the only terminal anything passes)/;
function following(device, run) {
  for (;;) {
    try {
      return run();
    } catch (error) {
      const m = error?.name === 'CallError' && UNDRIVEN.exec(error.message);
      if (!m || device.stripped.includes(m[1])) throw error;
      device.stripped.push(m[1]);
      device.drives[m[1]] = {};
      device.held[m[1]] = {};
    }
  }
}

// 1.x's solve options by their 2.0 names (the CallError each 1.x name meets names it)
function solveOptions(opts) {
  if (opts === undefined) return {};
  if (!isObj(opts)) return { _bad: opts };
  const { tol, maxSteps, continuation: _c, ...rest } = opts;
  const numerics = { ...(tol !== undefined && { rtol: tol }), ...(maxSteps !== undefined && { maxIterations: maxSteps }) };
  return { ...rest, ...(Object.keys(numerics).length && { numerics }) };
}
function doSolve(device, [opts] = []) {
  // (a pending regrid's settle is this solve: from the carried state, at the drive the call holds)
  const o = solveOptions(opts);
  if (o._bad !== undefined) return refused('solve: options must be an object');
  const r = following(device, () => device.dev.solve({ ...(device.cur && { from: device.cur }), ...controlsFor(device, device.time), ...o }));
  if (!r.ok) return failed(r);
  device.cur = r;
  device.unsettled = false;
  device.held = heldAfter(device, device.time);
  return readout(device, r, { steady: true });
}

function doTime(device, kind, [end, opts = {}]) {
  const step = kind === 'step';
  if (!isObj(opts)) return refused(`${kind}: options must be an object`);
  // 1.x's step(0) (or NaN, an animation's first frame) and advance() to where it already is take no
  // step and change nothing, its pending drive included: the state read as it is. (2.0's by: 0 would
  // apply the drive's jump.) Before any state there is none to read: dropped, as a cold readout is.
  if ((step && (end === 0 || Number.isNaN(end))) || (!step && end === device.time)) {
    if (!device.cur) return refused(`${kind}(${end}) takes no step, and 2.0 has no unsolved state to read`, { dropped: true });
    return readout(device, device.cur, { steady: steadyHeld(device), ...(!step && { done: true }) });
  }
  const o = {};
  for (const [k, v] of Object.entries(opts)) {
    if (v === undefined) continue;
    if (step || k === 'method' || k === 'budgetMs') o[k] = v; // (a step's other options: 2.0 refuses each by name)
    else if (k === 'tol') o.rtol = v;
    else if (k === 'dtMax') o.maxStep = v;
    else if (k === 'dt0') (o.numerics ??= {}).initialStep = v;
    else if (k === 'maxSteps') (o.numerics ??= {}).maxAttempts = v;
    else if (k === 'probes') continue; // (a trace: the oracle compares the state at the call's end)
    else o[k] = v;
  }
  const t0 = device.time;
  const span = step ? { by: end, step: end, method: o.method ?? 'be' } : { to: end, ...(o.method !== undefined && { method: o.method }) };
  delete o.method;
  const unsettled = settled(device);
  if (unsettled) return unsettled;
  const startAmounts = device.cur ? amountsOf(device.cur) : null;
  const r = following(device, () => device.dev.advance({ ...(device.cur && { from: device.cur }), ...span, ...controlsFor(device, t0, { waves: true }), ...o }));
  if (!r.ok) return failed(r, `${kind}: `);
  const accepted = r.diagnostics?.accepted ?? 0;
  device.cur = r;
  device.time = r.time;
  device.held = heldAfter(device, device.time);
  // (the length of the last accepted step, for the round-off term of a transient's currents, isn't a
  // public readout: a step's is its dt; an advance's span over its accepted steps stands for it)
  const out = readout(device, r, {
    steady: false, ...(!step && { done: r.done }), transient: accepted > 0,
    dt: step ? end : accepted > 0 ? (r.time - t0) / accepted : undefined, startAmounts: startAmounts ?? amountsOf(r),
  });
  // 1.x's step readout spreads a jump's instantaneous charge over the step; 2.0 keeps the impulse
  // apart (r.impulses). Translate only that convention.
  if (step && end > 0) {
    for (const event of r.impulses ?? []) {
      for (const [name, part] of Object.entries(event.terminals ?? {})) {
        if (out.data.state.terminals[name]) out.data.state.terminals[name].current += part.charge / end;
      }
    }
  }
  return out;
}

function doImpedance(device, [frequencies, opts = {}]) {
  if (!isObj(opts)) return refused('impedance: options must be an object');
  const { terminal = 'right', profiles: _p, ...rest } = opts; // (profiles: the response inside, which the oracle doesn't compare)
  const unsettled = settled(device);
  if (unsettled) return unsettled;
  const s = following(device, () => device.dev.solve({ ...(device.cur && { from: device.cur }), ...controlsFor(device, device.time) }));
  if (!s.ok) return failed(s, 'impedance: the steady state: ');
  const z = device.dev.impedance({ from: s, terminal, f: frequencies, ...rest });
  if (!z.ok) {
    let why = z.reason;
    try { why += ` (${z.points.filter((p) => !p.ok).map((p) => `f = ${p.omega / (2 * Math.PI)} Hz: ${p.reason}`).join('; ')})`; } catch { /* no points */ }
    return refused(`impedance: ${why}`, { warnings: warningsOf(z) });
  }
  device.cur = s;
  device.held = heldAfter(device, device.time);
  return {
    status: 'ok', warnings: warningsOf(z), context: context(device),
    data: { f: Array.from(frequencies), Z: { re: Array.from(z.Z.re), im: Array.from(z.Z.im) }, impedanceError: z.points.map((p) => p.roundoff) },
  };
}

const VERDICT = { stable: 'no growing mode found' }; // (1.x's words for 2.0's: docs/migration.md change 5)
function doStability(device, [opts = {}]) {
  if (!isObj(opts)) return refused('stability: options must be an object');
  if (!steadyHeld(device)) return refused('stability: solve() first: 2.0 analyses a steady state you pass (from), and the device holds none at its present drive');
  const { frequencies, shifts, kBar: _k, debug: _d, profiles: _p, ...rest } = opts; // (dropped: internals; every mode carries its profile)
  const list = [...(shifts ?? []).map((s) => (typeof s === 'number' ? { re: s, im: 0 } : s)), ...(frequencies ?? []).map((f) => ({ re: 0, im: 2 * Math.PI * f }))];
  const r = device.dev.stability({ from: device.cur, ...(list.length && { shifts: list }), ...rest });
  let modes = [];
  try { modes = r.modes.map(({ re, im, error }) => ({ re, im, error })); } catch { /* none */ }
  return {
    status: r.ok ? 'ok' : 'refused', warnings: warningsOf(r), context: context(device),
    ...(!r.ok && { message: r.reason }),
    data: { verdict: VERDICT[r.verdict] ?? r.verdict, reason: r.reason, modes },
  };
}

function doBranch(device, [opts = {}]) {
  if (!isObj(opts)) return refused('branch: pass an options object with at least { to }');
  if (!steadyHeld(device)) return refused('branch: solve() first: 2.0 traces from a steady state you pass (from), and the device holds none at its present drive');
  const { terminal = 'right', to, maxSteps, step, stability, solutions, budgetMs, ...rest } = opts;
  const numerics = { ...(maxSteps !== undefined && { maxSteps }), ...(step !== undefined && { step }) };
  const r = device.dev.branch({ from: device.cur, terminal, to, ...(stability !== undefined && { stability: !!stability }),
    ...(budgetMs !== undefined && { budgetMs }), ...(Object.keys(numerics).length && { numerics }), ...rest });
  const kind = device.drives[terminal]?.I !== undefined ? 'I' : 'V';
  const terms = (t) => Object.fromEntries(Object.entries(t).map(([k, v]) => [k, { V: v.V, current: v.current }]));
  let points = [];
  try {
    points = r.points.map((p) => {
      const lead = p.stability?.modes?.length ? p.stability.modes.reduce((a, b) => (b.re > a.re ? b : a)) : null;
      const point = {
        drive: kind === 'I' ? p.I : p.source ?? p.V,
        terminals: terms(p.terminals),
        stability: p.stability && { verdict: VERDICT[p.stability.verdict] ?? p.stability.verdict, ...(lead && { rate: lead.re, im: lead.im, error: lead.error }) },
      };
      if (solutions) {
        const s = device.dev.solve({ from: p.state });
        if (s.ok) Object.assign(point, { state: stateOf(s, { steady: true }), warnings: warningsOf(s) });
      }
      return point;
    });
  } catch { /* a failed branch keeps no points */ }
  let events = [];
  try {
    events = r.events.filter((e) => e.kind !== 'end').map((e) => ({
      kind: e.kind === 'mismatch' ? 'stability mismatch' : e.kind, drive: kind === 'I' ? e.I ?? e.V : e.source ?? e.V,
      ...(e.terminals && { terminals: terms(e.terminals) }), ...(e.between && { between: e.between }),
    }));
  } catch { /* none */ }
  const data = { terminal, driveKind: kind, end: r.end ?? (r.ok ? 'done' : `refused: ${r.reason}`), events, points };
  return { status: r.ok ? 'ok' : 'refused', ...(!r.ok && { message: r.reason }), warnings: warningsOf(r), context: context(device), unread: UNREAD, data };
}

// a 2.0 definition's hardware: its drives stripped (each a control of the call, never an edit)
function hardware(def2) {
  const out = copy(def2);
  for (const c of Object.values(out.contacts ?? {})) if (isObj(c)) for (const k of ['V', 'I', 'R']) delete c[k];
  for (const p of Object.values(out.ports ?? {})) if (isObj(p)) for (const k of ['V', 'I', 'R']) delete p[k];
  return out;
}
const gridOf = (def2) => ({ grid: def2.grid, regions: Object.fromEntries((def2.regions ?? []).map((r) => [r?.name, r?.grid])) });
function withoutGrid(def2) {
  const out = copy(def2);
  delete out.grid;
  for (const r of out.regions ?? []) if (isObj(r)) delete r.grid;
  return out;
}
// '/'-paths by name for what changed between two drive-free 2.0 definitions, each value whole at the
// deepest level both share, to three names deep (a region's field by its name, a contact's or port's by
// its key, a face's by 'A|B')
function editPaths(a, b, names) {
  const patch = {};
  const named = (list) => Array.isArray(list) && list.every((x) => isObj(x) && typeof x.name === 'string');
  function walk(x, y, path) {
    if (same(x, y)) return;
    if (path.length < 3 && isObj(x) && isObj(y)) {
      for (const k of new Set([...Object.keys(x), ...Object.keys(y)])) walk(x[k], y[k], [...path, k]);
      return;
    }
    if (path.length < 3 && named(x) && named(y) && same(x.map((r) => r.name), y.map((r) => r.name))) {
      x.forEach((r, k) => walk(r, y[k], [...path, r.name]));
      return;
    }
    if (path.length === 1 && path[0] === 'interfaces' && Array.isArray(x) && Array.isArray(y) && x.length === y.length) {
      x.forEach((f, k) => walk(f ?? {}, y[k] ?? {}, ['interfaces', `${names[k]}|${names[k + 1]}`]));
      return;
    }
    patch[path.join('/')] = y;
  }
  walk(a, b, []);
  return patch;
}

function doSet(device, patch) {
  if (!isObj(patch)) return refused('set: the patch must be an object', { oneX: true });
  let def1;
  try {
    def1 = patched(device.def, patch);
  } catch (error) {
    if (error instanceof OneX) return refused(error.message, { oneX: true });
    throw error;
  }
  if (same(def1, device.def)) return { status: 'ok', warnings: [] };
  const unsettled = settled(device);
  if (unsettled) return unsettled;
  const was = to2(device.def), now = to2(def1);
  for (const t of [was, now]) for (const name of device.stripped) { t.drives[name] = {}; const c = name === 'left' || name === 'right' ? t.def2.contacts?.[name] : t.def2.ports?.[name]; if (c) delete c.V; }
  const hwWas = hardware(was.def2), hwNow = hardware(now.def2);
  if (same(hwWas, hwNow)) {
    device.def = def1;
    device.drives = now.drives;
    return { status: 'ok', warnings: [] };
  }
  if (!device.cur) {
    // (no state to carry: a page writes the new definition)
    const dev = compileFollowing(now.def2, now.drives, device.stripped);
    Object.assign(device, { def: def1, dev, drives: now.drives, held: heldAfter({ drives: now.drives }, device.time) });
    return { status: 'ok', warnings: [] };
  }
  let dev = device.dev, cur = device.cur;
  const warnings = [];
  // 1.x switches a terminal's kind of drive (V ↔ I, or behind R) at the set, so a carry that follows
  // carries a terminal of the new kind (a floating plate keeps its charge); 2.0 switches at a call, so
  // a pending switch is applied first, at the same instant (advance by: 0, the state carried exactly)
  device.drives = now.drives; // (the set's own drives too: 1.x applies them with the rebuild)
  const kindOf = (d) => (d?.I !== undefined ? 'I' : d?.R !== undefined && d.R !== 0 ? 'R' : 'V');
  const switched = Object.keys(device.drives).filter((n) => Object.keys(device.drives[n]).length && kindOf(plainDrive(device.drives[n], device.time)) !== kindOf(device.held[n]));
  if (switched.length) {
    const all = controlsFor(device, device.time), controls = {};
    for (const [k, byName] of Object.entries(all)) for (const n of switched) if (byName[n] !== undefined) (controls[k] ??= {})[n] = byName[n];
    const r = following(device, () => dev.advance({ from: cur, by: 0, ...controls }));
    if (!r.ok) return failed(r, 'set: a switch of a drive\'s kind before the carry: ');
    cur = r;
    for (const n of switched) device.held[n] = plainDrive(device.drives[n], device.time);
  }
  const regridded = !same(gridOf(hwWas), gridOf(hwNow));
  if (regridded) {
    const g = gridOf(hwNow), regions = Object.fromEntries(Object.entries(g.regions).filter(([, v]) => v !== undefined));
    dev = dev.regrid({ ...(g.grid ?? {}), ...(Object.keys(regions).length && { regions }) });
    const carried = dev.carry(cur);
    if (!carried.ok) return failed(carried, 'set: carry: ');
    warnings.push(...warningsOf(carried));
    cur = carried;
  }
  const edits = editPaths(withoutGrid(hwWas), withoutGrid(hwNow), was.names);
  // 1.x solves a regridded steady state again on its grid, at its old drive, before what follows
  // (src/index.js _settleRegrid at v1.26.0): at once where the same set changes more, else lazily, at
  // the next call that needs it (a solve, step, advance, impedance or set; not solution(), which reads
  // the interpolated state, and stability and branch refuse it)
  const settle = regridded && device.cur.state?.status === 'steady';
  if (settle && Object.keys(edits).length) {
    const s = dev.solve({ from: cur });
    if (!s.ok) return failed(s, 'set: the regridded steady state: ');
    cur = s;
  }
  if (Object.keys(edits).length) {
    dev = dev.edit(edits);
    const carried = dev.carry(cur);
    if (!carried.ok) return failed(carried, 'set: carry: ');
    warnings.push(...warningsOf(carried));
    cur = carried;
  }
  // (a drive is the call's, never an edit: the carried state keeps the drive it holds, and the next
  // call names what differs)
  Object.assign(device, { def: def1, dev, drives: now.drives, cur, unsettled: settle && !Object.keys(edits).length });
  return { status: 'ok', warnings };
}

// a pending regrid's steady state, solved again at the drive it holds (1.x's _settleRegrid)
function settled(device) {
  if (!device.unsettled) return null;
  const s = device.dev.solve({ from: device.cur });
  if (!s.ok) return failed(s, 'the regridded steady state, settled: ');
  device.cur = s;
  device.unsettled = false;
  return null;
}

function doSolution(device) {
  if (!device.cur) return refused('solution(): 2.0 has no unsolved state (a cold-start readout before any solve is dropped: docs/migration.md, "The calls")', { dropped: true });
  return readout(device, device.cur, { steady: steadyHeld(device) }); // (1.x's solution() reads no done)
}

// A call 1.x would have made that changes the device leaves this one behind it when refused (a set
// 1.x itself refuses excepted): every later call would compare a different device, so the scenario
// stops there, as the replay stops at a refused constructor. A refused solve, impedance or analysis
// changes nothing in either version.
const CHANGES = new Set(['step', 'advance', 'set']);

export function call(device, kind, args) {
  if (device.behind) return refused(`not run: ${device.behind}`);
  const result = run(device, kind, args);
  if (result.status === 'refused' && CHANGES.has(kind) && !result.oneX && !result.dropped) {
    device.behind = `an earlier ${kind}() was refused (${result.message})`;
  }
  delete result.oneX;
  return result;
}

function run(device, kind, args) {
  try {
    if (kind === 'solve') return doSolve(device, args);
    if (kind === 'step' || kind === 'advance') return doTime(device, kind, args);
    if (kind === 'solution') return doSolution(device);
    if (kind === 'set') return doSet(device, args[0]);
    if (kind === 'impedance') return doImpedance(device, args);
    if (kind === 'stability') return doStability(device, args);
    if (kind === 'branch') return doBranch(device, args);
    return refused(`${kind}(): no such call in 1.x's replay`);
  } catch (error) {
    // 2.0's own refusals of a call (a CallError, a DefinitionError from edit or compile, a ResultError)
    // are refusals; anything else is a fault in 2.0 or here, marked so the comparison shows it
    const expected = ['CallError', 'DefinitionError', 'ResultError', 'KitError'].includes(error?.name);
    return refused(`${expected ? '' : 'adapter or 2.0 fault '}(${error?.name}) ${kind}: ${error?.message}`);
  }
}
