// Runs node code written against src/ on the bundle in dist/ (npm run build): preloaded with
// `node --import ./tools/dist-hook.js …`, it resolves each import of a public entry, src/index.js,
// kit.js, plot.js, worker.js and worker-thread.js, to dist/'s, and refuses an import of any other
// module of src/ (that module would be a second copy of driftlet beside the bundle's, its own
// results and its own error classes: such a test reads internals and isn't a consumer's). Worker
// threads inherit the preload, so a Node worker serving driftlet/worker runs dist/ too.
// Used by tools/dist-test.js (npm run test:dist) and by smoke's and latency's DIST=1 (tools/serve.js).
import { registerHooks } from 'node:module';
import { existsSync } from 'node:fs';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { join } from 'node:path';

const root = fileURLToPath(new URL('..', import.meta.url));
export const ENTRIES = ['index.js', 'kit.js', 'plot.js', 'worker.js', 'worker-thread.js'];
// (modules of src/ a test may load beside dist/: pure functions, with no state, no classes and no
// imports, of which a second copy changes nothing; the kinetics demos' tests read Marcus's closed form)
const PURE = ['kernels/marcus.js'];
if (!ENTRIES.every((f) => existsSync(join(root, 'dist', f)))) throw new Error('dist-hook: dist/ has no bundle: npm run build first');
const src = pathToFileURL(join(root, 'src/')).href, dist = pathToFileURL(join(root, 'dist/')).href;

registerHooks({
  resolve(specifier, context, next) {
    const r = next(specifier, context);
    if (!r.url.startsWith(src)) return r;
    const name = r.url.slice(src.length).replace(/[?#].*$/, '');
    if (ENTRIES.includes(name)) return { ...r, url: dist + name };
    if (PURE.includes(name)) return r;
    throw new Error(`dist-hook: ${context.parentURL ?? 'the entry'} imports src/${name}, which isn't a public entry (index, kit, plot, worker): it would load a second copy of driftlet beside dist/'s`);
  },
});
