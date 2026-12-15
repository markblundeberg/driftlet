// A driftlet error that nothing on the page catches is written on the page, where a learner can read it and pass it on:
// in a console nobody opens, a page whose definition is refused only stays blank.
//
// CONTRACT
//
// ours(error), from the constructor of each public error: where there's a document, the page's uncaught errors and
// unhandled rejections are watched from the first such error on (importing driftlet, or catching its errors, adds
// nothing to a page). One that is ours is shown in a bar along the window's foot: one bar, the latest error's, with a
// button that closes it, and closed it stays for that message. A page's own handler that calls preventDefault() keeps it off. In a Worker, or Node, nothing.
const OURS = new WeakSet();
const closed = new Set();
let watching = false, bar = null;

function show(error) {
  if (!bar) {
    bar = document.createElement('div');
    bar.setAttribute('role', 'alert');
    bar.setAttribute('data-driftlet', 'error');
    bar.style.cssText = 'position:fixed;left:0;right:0;bottom:0;z-index:2147483647;display:flex;gap:1em;align-items:start;justify-content:space-between;max-height:40vh;overflow:auto;padding:.7em 1em;border-top:2px solid #c8452d;background:Canvas;color:CanvasText;font:14px/1.45 system-ui,sans-serif;text-align:left';
    const close = document.createElement('button');
    close.type = 'button';
    close.textContent = '×';
    close.style.cssText = 'all:revert;flex:none'; // (the page's own button styles off)
    close.setAttribute('aria-label', 'close');
    close.addEventListener('click', () => { closed.add(bar.firstChild.textContent); bar.remove(); });
    bar.append(document.createElement('span'), close);
  }
  const text = `A mistake in this page stopped part of it. To have it mended, paste this to whoever made the page, or to the AI that did: ${error.name}: ${error.message}`;
  if (closed.has(text) || (bar.isConnected && bar.firstChild.textContent === text)) return; // (a frame that fails at every turn)
  bar.firstChild.textContent = text;
  (document.body ?? document.documentElement).append(bar);
}

/** Show this error on the page if nothing catches it. @param {Error} error */
export function ours(error) {
  if (typeof document === 'undefined' || typeof addEventListener !== 'function') return;
  OURS.add(error);
  if (watching) return;
  watching = true;
  // (after every other handler, so that one that prevents the default has been heard)
  const see = (event, it) => { if (OURS.has(it)) setTimeout(() => { if (!event.defaultPrevented) show(it); }); };
  addEventListener('error', (e) => see(e, e.error));
  addEventListener('unhandledrejection', (e) => see(e, e.reason));
}
/** This one is no mistake (a call a page gave up by closing its Worker): never shown. @param {Error} error */
export function quiet(error) { OURS.delete(error); return error; }
