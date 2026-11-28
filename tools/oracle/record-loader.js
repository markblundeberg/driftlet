// A Node module loader scoped to the target checkout. The source files on disk are untouched.
import { fileURLToPath } from 'node:url';

const capture = new URL('./capture.js', import.meta.url).href;
const testShim = new URL('./node-test-shim.js', import.meta.url).href;
let paths;

export function initialize(urls) {
  paths = urls;
}

export async function resolve(specifier, context, next) {
  if (specifier === 'node:test' && context.parentURL?.startsWith(paths.tests)) {
    return next(testShim, context);
  }
  return next(specifier, context);
}

function insert(source, anchor, code, url) {
  if (source.split(anchor).length !== 2) {
    throw new Error(`oracle record: expected one "${anchor}" in ${fileURLToPath(url)}`);
  }
  return source.replace(anchor, () => `${anchor}\n${code}`);
}

export async function load(url, context, next) {
  const loaded = await next(url, context);
  if (![paths.device, paths.stress, paths.combos].includes(url)) return loaded;
  let source = loaded.source.toString();
  if (url === paths.device) {
    source = insert(source, 'constructor(def) {', '    oracleConstruct(this, def);', url);
    source = `import { construct as oracleConstruct, instrument as oracleInstrument } from '${capture}';\n${source}\noracleInstrument(Device);\n`;
  } else if (process.env.DRIFTLET_ORACLE_SUITE !== 'test') {
    if (url === paths.stress) {
      source = insert(source, 'for (const k of ks) {', '    oracleBench({ suite: "stress", family, index: k });', url);
    } else {
      source = insert(source, 'for (const k of ks) {', '    oracleBench({ suite: "combos", family: name, index: k });', url);
      source = insert(source, '    for (const p of which) {',
        '      oracleBench({ suite: "combos", family: name, index: k, property: p });', url);
    }
    source = `import { bench as oracleBench } from '${capture}';\n${source}`;
  }
  return { ...loaded, source };
}
