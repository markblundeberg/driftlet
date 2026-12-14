// ?embed: a demo in another page's frame. Its controls and its figures show; the site's header, the page's
// prose and its code don't, and a line at the foot links to the whole page, where those are. Loaded by
// every demo in its head (a plain script, so that it has run before anything is drawn).
//
//   <iframe src="https://marklundeberg.com/driftlet/demos/pn.html?embed" title="pn junction" loading="lazy"
//     style="width: 100%; height: 900px; border: 0"></iframe>
//
//   ?embed=levels,iv   only these figures, by the ids they have in the page's source
//   &V=0.5             a slider's value at the start, by its id (as on the page itself)
//   &theme=light       light, or dark, whatever the reader's system is: for a page that has only one (a dark page
//                      declares color-scheme: dark, or the browser puts a backdrop behind the frame)
//
// The frame tells the page around it how tall it is, as { driftlet: 'height', height } in CSS pixels, when
// it loads and whenever that changes. One listener serves every frame on a page:
//
//   addEventListener('message', (e) => {
//     if (e.data?.driftlet !== 'height') return;
//     for (const f of document.querySelectorAll('iframe')) if (f.contentWindow === e.source) f.style.height = `${e.data.height}px`;
//   });
(() => {
  const query = new URLSearchParams(location.search), page = document.documentElement, theme = query.get('theme');
  if (theme === 'light' || theme === 'dark') page.dataset.theme = theme;
  if (!query.has('embed')) return;
  page.classList.add('embed');

  const ids = query.get('embed').split(',').filter(Boolean).map((id) => `#${CSS.escape(id)}`).join(',');
  if (ids) {
    const style = document.createElement('style');
    style.textContent = `.grid > :not(${ids}, :has(${ids})), main > section:not(:has(${ids})) { display: none; }`;
    document.head.append(style);
  }

  document.addEventListener('DOMContentLoaded', () => {
    const foot = document.createElement('p'), link = document.createElement('a');
    foot.className = 'embed-foot';
    link.href = location.pathname;
    link.target = '_blank';
    link.textContent = 'About this simulation, and its code';
    foot.append(link, ' · solved live in your browser by driftlet');
    document.querySelector('main').append(foot);
    const tell = () => parent.postMessage({ driftlet: 'height', height: Math.ceil(document.body.getBoundingClientRect().height) }, '*');
    new ResizeObserver(tell).observe(document.body);
    addEventListener('load', tell);
  });
})();
