import { AsyncLocalStorage } from 'node:async_hooks';
import { appendFileSync } from 'node:fs';
import { getEnvironmentData, setEnvironmentData, threadId } from 'node:worker_threads';
import { join } from 'node:path';
import { snapshot } from './format.js';

const storage = new AsyncLocalStorage();
const originKey = 'driftlet-oracle-origin';
const testFile = process.env.DRIFTLET_ORACLE_TEST;
const journal = join(process.env.DRIFTLET_ORACLE_JOURNALS, `${process.pid}-${threadId}.jsonl`);
const instances = new WeakMap();
let benchOrigin, nextID = 0;

export function inTest(name, callback) {
  const origin = {
    suite: 'test',
    file: testFile,
    test: [storage.getStore()?.test, name].filter(Boolean).join(' › '),
  };
  // The suite starts its Workers and subprocesses from serial test callbacks.
  // AsyncLocalStorage supplies the origin of calls in the main test thread.
  const previous = getEnvironmentData(originKey);
  setEnvironmentData(originKey, origin);
  const old = process.env.DRIFTLET_ORACLE_TEST_NAME;
  process.env.DRIFTLET_ORACLE_TEST_NAME = origin.test;
  return storage.run(origin, async () => {
    try {
      return await callback();
    } finally {
      if (old === undefined) delete process.env.DRIFTLET_ORACLE_TEST_NAME;
      else process.env.DRIFTLET_ORACLE_TEST_NAME = old;
      setEnvironmentData(originKey, previous);
    }
  });
}

export function bench(origin) {
  benchOrigin = origin;
}

function log(event) {
  appendFileSync(journal, `${JSON.stringify(event)}\n`);
}

export function construct(device, definition) {
  const origin = storage.getStore() ?? benchOrigin ?? getEnvironmentData(originKey) ?? {
    suite: 'test',
    file: testFile,
    test: process.env.DRIFTLET_ORACLE_TEST_NAME ?? '(module setup)',
  };
  const id = nextID++;
  let def;
  try {
    def = snapshot(definition);
  } catch (error) {
    log({ id, origin, skipped: error.message });
    return;
  }
  instances.set(device, { id, nested: false, solverAccess: false });
  log({ id, origin, definition: def });
}

export function instrument(Device) {
  const proto = Device.prototype;
  for (const [kind, descriptor] of Object.entries(Object.getOwnPropertyDescriptors(proto))) {
    if (kind === 'constructor' || kind.startsWith('_') || typeof descriptor.value !== 'function') continue;
    const method = descriptor.value;
    Object.defineProperty(proto, kind, {
      ...descriptor,
      value: function (...args) {
        const entry = instances.get(this);
        if (!entry || entry.nested) return method.apply(this, args);
        entry.nested = true;
        try {
          let call;
          try {
            call = { kind, args: snapshot(args) };
          } catch (error) {
            call = { kind, skipped: error.message };
          }
          log({ id: entry.id, call });
          return method.apply(this, args);
        } finally {
          entry.nested = false;
        }
      },
    });
  }

  const solver = Object.getOwnPropertyDescriptor(proto, 'solver');
  if (solver?.get) {
    Object.defineProperty(proto, 'solver', {
      ...solver,
      get() {
        const entry = instances.get(this);
        if (entry && !entry.nested && !entry.solverAccess) {
          entry.solverAccess = true;
          log({ id: entry.id, solverAccess: true });
        }
        return solver.get.call(this);
      },
    });
  }
}
