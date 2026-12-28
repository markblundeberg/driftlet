// The demo pages' helpers that need no driftlet: the page's own code
// shown as a worked example, slider state from the URL, the pause, the slice's cell notation, and
// the level diagrams and profiles drawn to line up beneath them (given driftlet's plot and kit).
//
// A page imports them through './common.js', which binds them to driftlet; nothing here imports
// driftlet itself.

// The page's module script, with its imports as they'd read from the package, in a panel.
export function showCode() {
  const script = document.querySelector('script[type="module"]');
  const code = script.textContent
    .replace(/^\n/, '')
    .replace(/'\.\.\/(?:src|dist)\/index\.js'/g, "'driftlet'") // (dist/ on the site: tools/site.js)
    .replace(/'\.\.\/(?:src|dist)\/(kit|plot|worker)\.js'/g, "'driftlet/$1'");
  const details = document.createElement('details');
  details.className = 'code';
  details.innerHTML = '<summary>The code (the whole page script; <code>chart</code> and <code>common.js</code> are this site’s small helpers)</summary><pre><code></code></pre>';
  details.querySelector('pre code').textContent = code;
  if (!new URLSearchParams(location.search).has('shot')) document.querySelector('main').append(details);
}

// The width to draw a diagram at in an element: its own (less the panel's padding) where that's
// narrower than asked, as on a phone, so the text keeps its size instead of shrinking with the drawing.
export function fitted(el, width = 720) {
  const w = el?.clientWidth;
  return typeof w === 'number' && w > 0 ? Math.min(width, Math.max(300, Math.floor(w - 12))) : width;
}

// Whether the page is dark: as ?theme= has it (embed.js), or else as the reader's system does.
export function isDark() {
  const theme = new URLSearchParams(location.search).get('theme');
  return theme === 'light' || theme === 'dark' ? theme === 'dark' : globalThis.matchMedia?.('(prefers-color-scheme: dark)').matches ?? false;
}

// levels() and profiles(), drawn by a tree's plot: `bandDiagram` and `levelChart` from its
// driftlet/plot, and `layout(sol)` reading a result's regions and species in that tree's way:
// { regions, faces, name(species) → its typeset name, role(species) → { role, slot } }.
export function drawings({ bandDiagram, levelChart, layout }) {
  // A level diagram from driftlet/plot into an element.
  function levels(el, sol, opts = {}) {
    el.innerHTML = bandDiagram(sol, { height: 380, ...opts, width: fitted(el, opts.width ?? 720) });
  }

  // Concentration profiles drawn like the level diagrams (same layout, x axis and species colours),
  // so they line up beneath them: levelChart() takes any lines as traces. Each entry of `species` is
  // a name, or { name, c, label, kind } to draw some other profile in that species' colour (kind
  // 'standard' draws it thin), or { c, label, kind, role } for a profile of no species (role
  // 'redox', or none for muted). `scale` converts units; `log` draws log₁₀, with powers of ten.
  function profiles(el, sol, { species, title, ylabel = 'concentration (mol/m³)', range, xlim, scale = 1, log = false, labels = {}, width = 720, height = 300 }) {
    const f = log ? (c) => (c > 0 ? Math.log10(c * scale) : NaN) : (c) => c * scale;
    const lay = layout(sol);
    const series = species.map((entry) => {
      const { name, c = sol.c[name], label = labels[name] ?? `c_{${lay.name(name)}}`, kind = 'level', role } = typeof entry === 'string' ? { name: entry } : entry;
      return { id: `c:${name}:${label}`, label, kind, ...(name === undefined ? { role, slot: 0 } : lay.role(name)), y: Array.from(c, f) };
    });
    if (!range) {
      const [xs, xe] = xlim ?? [sol.x[0], sol.x.at(-1)];
      const shown = series.flatMap((s) => s.y.filter((v, g) => Number.isFinite(v) && sol.x[g] >= xs && sol.x[g] <= xe));
      const lo = Math.min(...shown), hi = Math.max(...shown);
      // (from 0, padded on the far side: below for data all negative, where 1.08 × hi clipped its top.
      // An end within roundoff of 0, 1e-9 of the data's scale, is 0: junction's zinc preset's
      // φ − φ_left tops out at exactly 0 on one tree and 1.6e-13 mV on another, and the padding
      // jumped to the top, the curve 16 px lower with a −20 mV tick added: 2.0/speed-a, dec6-fixes)
      const tiny = 1e-9 * Math.max(Math.abs(lo), Math.abs(hi));
      const a = lo < -tiny ? lo : 0, b = hi > tiny ? hi : 0, pad = 0.08 * (b - a);
      range = log ? [Math.floor(lo - 0.2), Math.ceil(hi + 0.2)] : b > a ? [b > 0 ? a : a - pad, b > 0 ? b + pad : b] : [0, 1];
    }
    const tr = { x: sol.x, series, regions: lay.regions, faces: lay.faces, range };
    el.innerHTML = levelChart(tr, { width: fitted(el, width), height, title, ylabel, range, xlim, ytick: log ? powerOfTen : undefined });
  }
  return { levels, profiles };
}
const superscript = (n) => String(n).replace(/[-0-9]/g, (d) => '⁻⁰¹²³⁴⁵⁶⁷⁸⁹'['-0123456789'.indexOf(d)]);
const powerOfTen = (v) => (Number.isInteger(v) ? `10${superscript(v)}` : '');

// Whether a page's heavy solves (its sweeps) go to a Web Worker, driftlet/worker's compileInWorker
// and live(def, { worker }): in a browser, yes. Not in a screenshot (?shot), which runs on headless
// Chrome's virtual time, where no Worker's answer ever arrives, nor where there's no Worker (a test's
// stand-in page in Node): those solve on the page's thread. Either way the numbers are the same, a
// Worker's result being its device's own to the last bit.
export const offThread = typeof Worker === 'function' && !new URLSearchParams(location.search).has('shot');

// A slow answer (a sweep in a Worker) asked for as the controls move. The function returned starts
// job() unless one is running; asked again meanwhile, it runs job() once more when that one ends,
// so a drag that outruns the Worker is answered at its latest value (job reads the controls itself,
// when it starts), not move by move. While a job runs, the elements in `stale` are marked stale
// (style.css fades them): the last answer stays in view until the new one is drawn. A throw from job
// goes to say(error). Returns a promise that settles when the last job asked for has ended.
export function latest(job, { stale = [], say = console.error } = {}) {
  let running = null, again = false;
  const mark = (on) => {
    for (const el of stale) el?.classList.toggle('stale', on);
  };
  return () => {
    if (running) {
      again = true;
      return running;
    }
    mark(true);
    running = (async () => {
      do {
        again = false;
        try {
          await job();
        } catch (e) {
          say(e);
        }
      } while (again);
      running = null;
      mark(false);
    })();
    return running;
  };
}

// Long pure-JS work on the page's thread (a theory line, point by point) made to give way: a page
// calls `await give()` between its pieces, and it yields to the page (a macrotask) once `ms` have
// passed since it last did, so the page paints and a slider moves while the work runs. Where solves
// don't go to a Worker (offThread false: a screenshot, a stand-in page) it never yields, and the work
// runs straight through, as it did.
export function giver(ms = 12) {
  let since = performance.now();
  return async () => {
    if (!offThread || performance.now() - since < ms) return;
    await new Promise((resolve) => setTimeout(resolve, 0));
    since = performance.now();
  };
}

// The kit's checks of a page's state, in a <details> panel (its <summary> and <pre>), run when the
// panel is opened rather than on every move: check() compiles the device and solves it on the page's
// thread, up to a second. The function returned takes the state on screen and what it is, in words;
// open, the panel judges it once the states stop coming for 300 ms; closed, it says it will when
// opened. Its summary always names the state it judged and the time, so an earlier verdict can't pass
// for this state's. judge(state) is the page's check: check(state), or with options.
export function checksPanel(details, judge) {
  const summary = details.querySelector('summary'), pre = details.querySelector('pre');
  let state = null, what = '', judged = null, timer = 0;
  const run = () => {
    if (!state || judged === state) return;
    clearTimeout(timer);
    if (!details.open) return void (summary.textContent = `checks on ${what}: open to run them`);
    summary.textContent = `checks on ${what}: running…`;
    timer = setTimeout(() => {
      const [s, w] = [state, what], report = judge(s), at = new Date().toLocaleTimeString();
      judged = s;
      summary.textContent = `checks on ${w}, run at ${at}: ${report.ok ? 'all pass' : 'something to look at'}`;
      pre.textContent = report.text;
      run();
    }, 300);
  };
  details.addEventListener('toggle', run);
  return (s, w) => {
    [state, what] = [s, w];
    run();
  };
}

// A definition as an edit of a device of the same shape (the same materials and bulk reactions, and
// regions by name): each region, face, contact and light source whole. reach(held, def) is def's device from such a device held in a
// Worker (or a promise of one): edit(asEdit(def)), and regrid(def.grid) where the grids differ (an
// edit keeps the device's grid), so one Worker serves every variant a page's sweeps need. The same
// numbers as compiling def afresh, to the bit (edit and regrid compile the definition they make); the
// caller frees the device it gets (dev.release(), a Worker's). A variant whose regions start from
// another composition (c0) isn't one: an edit refuses it, a cold start's, so compile it afresh.
export const asEdit = (def) => Object.fromEntries([
  ...def.regions.map((r) => [`regions/${r.name}`, r]),
  ...Object.entries(def.interfaces ?? {}).map(([key, face]) => [`interfaces/${key}`, face]),
  ...Object.entries(def.contacts ?? {}).map(([side, contact]) => [`contacts/${side}`, contact]),
  ...Object.entries(def.light ?? {}).map(([name, source]) => [`light/${name}`, source]),
]);
export async function reach(held, def) {
  const base = await held, dev = await base.edit(asEdit(def));
  if (JSON.stringify(def.grid) === JSON.stringify(base.definition.grid)) return dev;
  const regridded = await dev.regrid(def.grid);
  dev.release?.();
  return regridded;
}

// A slider's value from the URL (?V=0.4), for sharing a state or taking a screenshot.
// Whether an element is on screen, for a drawing loop that runs on by itself (the particles):
// it skips its work while scrolled away or hidden.
export function onScreen(el) {
  let seen = true;
  if (typeof IntersectionObserver === 'function') new IntersectionObserver(([e]) => (seen = e.isIntersecting)).observe(el);
  return () => seen && !document.hidden;
}

// ?t=… runs a transient straight to that time (a state to share, or a screenshot's): for the
// first run only. A restart plays from the start (it had jumped back there and stopped again).
// (Once a page, a page being its location: the browser's is one object for the page's life, and a
// stand-in DOM's is new each run, so tools/states.js running both trees in one process jumps each.)
let jumped = null;
export function jumpTo() {
  const t = jumped === location ? 0 : +new URLSearchParams(location.search).get('t') || 0;
  jumped = location;
  return t;
}
export const jumpPending = () => jumped !== location && +new URLSearchParams(location.search).get('t') > 0;

export function fromQuery(input) {
  const v = new URLSearchParams(location.search).get(input.id);
  if (v !== null) input.value = v;
}

// ?shot: just the title and the figures (for the gallery's thumbnails and the README).
if (new URLSearchParams(location.search).has('shot')) {
  const style = document.createElement('style');
  style.textContent = 'nav.site, main > p, main > ul, main > h2, .controls, details.code, .why, .illustration, .sketch { display: none !important; } h1 { margin-bottom: 10px; }';
  document.head.append(style);
}

// A live demo's pause: a button in its controls, and a pause of its own while the demo is
// scrolled out of view or the tab is hidden (back on when it returns, unless paused by hand), so
// a page doesn't keep a CPU busy unseen. The demo's frame loop asks `paused` before requesting its
// next frame; `resume` (called when it's unpaused) restarts the loop where it stopped. `watch` is
// the element whose visibility counts (default: the controls' section, or the page).
export function pauser(controls, resume, { watch } = {}) {
  let byHand = false, hidden = false, offscreen = false;
  const button = document.createElement('button');
  button.id = `${controls.id || 'controls'}-pause`;
  button.type = 'button';
  const paused = () => byHand || hidden || offscreen;
  const update = (was) => {
    button.textContent = byHand ? 'resume' : 'pause';
    if (was && !paused()) resume();
  };
  button.addEventListener('click', () => {
    const was = paused();
    byHand = !byHand;
    update(was);
  });
  // (Screenshots and ?t= states run headless on virtual time: never pause those.)
  if (!new URLSearchParams(location.search).has('shot')) {
    document.addEventListener('visibilitychange', () => {
      const was = paused();
      hidden = document.hidden;
      update(was);
    });
    const target = watch ?? controls.closest?.('section') ?? document.querySelector('main');
    // (Where there's no IntersectionObserver, as in a test's stub document, it just keeps running.)
    if (typeof IntersectionObserver !== 'undefined' && target) {
      new IntersectionObserver(([entry]) => {
        const was = paused();
        offscreen = !entry.isIntersecting;
        update(was);
      }).observe(target);
    }
  }
  update(false);
  controls.append(button);
  // (show(false): no button, on a page that runs only when asked)
  return { get paused() { return paused(); }, show: (on) => (button.hidden = !on) };
}

// The device's slice in cell notation, from its definition (the one the solver is given), so the
// caption under a page's sketch can't drift from the model: each region (layers of one name
// merged) and its thickness (not a metal's: it's one cell, whatever its length), between what
// holds each end. `names` renames a region or an end
// (by kind, 'contact', 'bath', 'closed', or by side, 'left', 'right'); `face(interface)` names a
// face worth showing (a membrane), or not. Either tree's definition: 1.x's materials and its list
// of interfaces, or 2.0's library pieces (materials merged by name) and faces keyed 'A|B'.
export function sliceNotation(def, names = {}, face = () => undefined) {
  const parts = [];
  const materials = Object.assign({}, ...(def.library ?? []).map((piece) => piece.materials), def.materials);
  const metal = (m) => materials[m]?.conductor !== undefined && materials[m]?.inserted === undefined; // (an insertion host is a conductor with a thickness)
  const faceAt = (i) => (Array.isArray(def.interfaces) ? def.interfaces[i] : def.interfaces?.[`${def.regions[i].name}|${def.regions[i + 1].name}`]);
  def.regions.forEach((r, i) => {
    const f = i > 0 ? face(faceAt(i - 1) ?? {}) : undefined;
    if (f) parts.push({ n: f });
    const n = names[r.name ?? r.material] ?? r.name ?? r.material, last = parts.at(-1);
    if (last && last.n === n && last.L !== undefined) last.L += r.length;
    else parts.push({ n, L: metal(r.material) ? undefined : r.length });
  });
  const size = (L) => {
    const [s, u] = L >= 1e-3 ? [1e3, 'mm'] : L >= 1e-6 ? [1e6, 'µm'] : [1e9, 'nm'];
    return `${+(L * s).toPrecision(2)} ${u}`;
  };
  const end = (c, side) => names[side] ?? (c?.bath ? names.bath ?? 'bath' : c?.terminal || c?.V !== undefined ? names.contact ?? 'contact' : names.closed ?? 'closed');
  const keep = (t) => t.replaceAll(' ', ' ').replaceAll('-', '‑'); // (each part on one line)
  return [end(def.contacts?.left, 'left'), ...parts.map((p) => (p.L === undefined ? p.n : `${p.n} ${size(p.L)}`)), end(def.contacts?.right, 'right')].map(keep).join(' | ');
}
