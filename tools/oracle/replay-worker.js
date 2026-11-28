import { existsSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { fixedClock, readJSON, restore, scenarioFiles } from './format.js';
import { v1Adapter } from './adapter-v1.js';

const [corpus, out, root, shard, count] = process.argv.slice(2);
const adapterPath = join(root, 'oracle-adapter.js');
const adapter = existsSync(adapterPath) ? await import(pathToFileURL(adapterPath).href) : await v1Adapter(root);
if (typeof adapter.create !== 'function' || typeof adapter.call !== 'function') {
  throw new Error('oracle adapter must export create(definition) and call(device, kind, args)');
}

function plainJSON(key, value) {
  if (ArrayBuffer.isView(value) && !(value instanceof DataView)) return Array.from(value);
  if (typeof value === 'number' && !Number.isFinite(value)) return String(value);
  return value;
}

for (const [index, file] of scenarioFiles(corpus).entries()) {
  if (index % Number(count) !== Number(shard)) continue;
  const { id, origin, definition, calls, solverAccess } = readJSON(join(corpus, file));
  const input = restore(definition);
  fixedClock();
  let device, constructor = { status: 'ok', warnings: [] };
  try {
    device = await adapter.create(input);
  } catch (error) {
    constructor = {
      status: 'refused',
      message: String(error?.message ?? error),
      warnings: error?.warnings ?? error?.details?.warnings ?? [],
    };
  }
  const results = [];
  for (const { kind, args, skipped } of calls) {
    let result;
    if (skipped) result = { status: 'skipped', message: skipped };
    else if (constructor.status === 'refused') {
      result = { status: 'refused', message: `not run: constructor refused: ${constructor.message}` };
    } else {
      // A missed call can change every later state. Keep the whole sequence, with the gap explicit.
      const inputs = restore(args);
      result = await adapter.call(device, kind, inputs);
      if (!['ok', 'refused'].includes(result?.status) ||
          (result.status === 'refused' && typeof result.message !== 'string')) {
        throw new Error(`${file} ${kind}: adapter must return { status: 'ok' } or { status: 'refused', message }`);
      }
    }
    results.push({ ...result, kind });
  }
  writeFileSync(join(out, file), `${JSON.stringify({ id, origin, solverAccess, constructor, calls: results }, plainJSON)}\n`);
}
