// A page that asks first: the reader draws what they think a curve will do, on the chart it will be
// drawn on, with a finger, a pen or the mouse; the run then goes over it.
//
//   const mine = guess(canvas, { xlim: [0, 8], ylim: [-100, 20], onchange: draw });
//   mine.ask(-73);                               // a fresh guess, from this value at the chart's left edge (or from ask(-73, 2)'s x)
//   mine.over(chart(canvas, { …, series: [mine.series(), …] })); // (demos/plot.js) each time it's drawn
//   mine.close();                                // the run starts: it stays as it was drawn
//   mine.at(1)                                   // its value there, NaN where nothing was drawn
//
// It's one curve, from the start to where the pen is: what lay to the right of the pen goes, and a gap
// to its left is joined up, so a few taps draw one too. ?guess=-20,-5,0 in the address draws one, its
// values spread evenly along the axis (given()).

export function guess(canvas, { xlim: [left, x1], ylim: [y0, y1], onchange, n = 120 }) {
  const x = new Array(n + 1).fill(NaN), y = new Array(n + 1).fill(NaN);
  const given = new URLSearchParams(location.search).get('guess');
  let x0 = left, axes, open = false, down = false, end = 0; // (end: the last column drawn)
  const to = (k, v) => {
    if (k <= end) y.fill(NaN, k), (end = k - 1);
    for (let j = end + 1, was = y[end]; j <= k; j++) y[j] = was + ((v - was) * (j - end)) / (k - end);
    end = k;
  };
  const draw = (e) => {
    const box = canvas.getBoundingClientRect(), [px, py] = axes.at(e.clientX - box.left, e.clientY - box.top);
    to(Math.min(n, Math.max(1, Math.round(((px - x0) / (x1 - x0)) * n))), Math.min(y1, Math.max(y0, py)));
  };
  canvas.addEventListener('pointerdown', (e) => {
    if (!open || !axes || e.button > 0) return;
    e.preventDefault();
    canvas.setPointerCapture(e.pointerId);
    down = true;
    draw(e);
    onchange();
  });
  canvas.addEventListener('pointermove', (e) => {
    if (!open || !down) return;
    for (const p of e.getCoalescedEvents?.() ?? []) draw(p);
    draw(e);
    onchange();
  });
  for (const over of ['pointerup', 'pointercancel']) canvas.addEventListener(over, () => (down = false));
  const reach = (o) => {
    open = o;
    down = false;
    canvas.style.touchAction = o ? 'none' : ''; // (a finger on the chart draws, until the run starts; then it scrolls the page)
    canvas.style.cursor = o ? 'crosshair' : '';
  };
  return {
    // Over the chart as just drawn: the dot to start from, and before anything is drawn, what to do.
    over(drawn) {
      axes = drawn;
      if (!open) return;
      const ctx = canvas.getContext('2d'), css = getComputedStyle(document.documentElement);
      ctx.fillStyle = css.getPropertyValue('--mark');
      ctx.beginPath();
      ctx.arc(...axes.to(x0, y[0]), 6, 0, 2 * Math.PI);
      ctx.fill();
      if (end > 0) return;
      ctx.fillStyle = css.getPropertyValue('--muted');
      ctx.font = '15px system-ui, sans-serif';
      ctx.textAlign = 'center';
      ctx.fillText('draw your guess here', ...axes.to((x0 + x1) / 2, (y0 + y1) / 2));
    },
    ask(start, from = left) {
      x0 = from;
      x.forEach((_, k) => (x[k] = x0 + ((x1 - x0) * k) / n));
      y.fill(NaN);
      [y[0], end] = [start, 0];
      reach(true);
    },
    close: () => reach(false),
    get asking() { return open; },
    get drawn() { return end > 0; },
    at: (at) => y[Math.round(((at - x0) / (x1 - x0)) * n)],
    series: (style) => ({ x, y, label: end > 0 ? 'your guess' : undefined, color: open ? 'var(--ink)' : 'var(--muted)', width: 2.5, dash: [2, 5], ...style }),
    // ?guess=…, once, on the page's first question
    given() {
      const v = (given ?? '').split(',').filter(Boolean).map(Number).filter(Number.isFinite);
      v.forEach((yk, j) => to(Math.round((n * (j + 1)) / v.length), yk));
    },
  };
}
