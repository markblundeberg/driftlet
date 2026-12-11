// After `npm run build`: dist/worker-thread.js's static imports become one top-level dynamic import each.
// The Worker's boot script imports the thread dynamically, which a page's script-src governs; Firefox
// fetches that module's own static imports as a worker, under worker-src, which an AI chat's canvas limits
// to blob:, so the thread would load and its chunk be refused. A dynamic import is fetched as a script in
// every engine. The statement is blanked in place (columns kept) and the import put on a new first line,
// with the source map shifted a line to match. Refuses a thread whose imports it can't read.
import { readFileSync, writeFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';

const file = fileURLToPath(new URL('../dist/worker-thread.js', import.meta.url));
const map = `${file}.map`;
let code = readFileSync(file, 'utf8');
const lines = [];
code = code.replace(/import\s*\{([^}]*)\}\s*from\s*"(\.\/[^"]+\.js)"\s*;?/g, (stmt, names, from) => {
  const pattern = names.split(',').map((n) => n.trim()).filter(Boolean).map((n) => n.replace(/^(\S+)\s+as\s+(\S+)$/, '$1:$2')).join(',');
  lines.push(`const{${pattern}}=await import(${JSON.stringify(from)});`);
  return ' '.repeat(stmt.length);
});
if (/(^|[;}\s])import\s*[{*"]/.test(code)) throw new Error('tools/thread-imports.js: dist/worker-thread.js has an import it can\'t rewrite');
if (lines.length === 0) throw new Error('tools/thread-imports.js: dist/worker-thread.js imports nothing: has the build changed?');
// (in a Worker started on the thread directly, messages that arrive during the await are held, and
// dispatched once it serves; driftlet's own boot script holds them itself and says so: driftletBoot)
const hold = 'const __held=typeof WorkerGlobalScope<"u"&&globalThis instanceof WorkerGlobalScope&&!globalThis.driftletBoot?[]:null,__hold=(e)=>__held.push(e.data);if(__held)addEventListener("message",__hold);';
const release = '\nif(__held){removeEventListener("message",__hold);for(const data of __held)dispatchEvent(new MessageEvent("message",{data}))}\n';
writeFileSync(file, `${hold}${lines.join('')}\n${code.replace(/\n?(\/\/# sourceMappingURL=\S+\s*)$/, `${release}$1`)}`);
const m = JSON.parse(readFileSync(map, 'utf8'));
m.mappings = `;${m.mappings}`;
writeFileSync(map, JSON.stringify(m));
