// The corpus uses JSON with path annotations for values JSON alone would change.
import { readdirSync, readFileSync, mkdirSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

const WHOLE = Symbol.for('driftlet.whole');

export function snapshot(input) {
  const special = [], ancestors = new Set();
  function visit(value, path) {
    let kind;
    if (value === undefined) kind = 'undefined';
    else if (typeof value === 'number' && !Number.isFinite(value)) kind = String(value);
    else if (Object.is(value, -0)) kind = '-0';
    if (kind) {
      special.push({ path, kind });
      return null;
    }
    if (value === null || ['boolean', 'number', 'string'].includes(typeof value)) return value;
    if (typeof value !== 'object') throw new TypeError(`cannot serialize ${typeof value}`);
    if (ancestors.has(value)) throw new TypeError('cannot serialize a cycle');
    ancestors.add(value);
    let result;
    if (Array.isArray(value)) {
      result = Array.from({ length: value.length }, (_, i) => {
        if (Object.hasOwn(value, i)) return visit(value[i], [...path, i]);
        special.push({ path: [...path, i], kind: 'hole' });
        return null;
      });
    } else if (ArrayBuffer.isView(value) && !(value instanceof DataView)) {
      const type = value.constructor.name;
      if (!typedArrays.has(type)) throw new TypeError(`cannot serialize ${type}`);
      result = Array.from(value, (x, i) => visit(x, [...path, i]));
      special.push({ path, kind: type });
    } else {
      if (Object.getPrototypeOf(value) !== Object.prototype && Object.getPrototypeOf(value) !== null) {
        throw new TypeError('cannot serialize a non-plain object');
      }
      result = Object.fromEntries(Object.keys(value).map((key) => {
        const field = Object.getOwnPropertyDescriptor(value, key);
        if (!('value' in field)) throw new TypeError('cannot serialize an accessor');
        return [key, visit(field.value, [...path, key])];
      }));
      if (value[WHOLE]) special.push({ path, kind: 'whole' });
      if (Object.getPrototypeOf(value) === null) special.push({ path, kind: 'null-prototype' });
    }
    ancestors.delete(value);
    return result;
  }
  const value = visit(input, []);
  return special.length ? { value, special } : { value };
}

const typedArrays = new Map([
  Int8Array, Int16Array, Int32Array, Uint8Array, Uint8ClampedArray, Uint16Array, Uint32Array,
  Float32Array, Float64Array,
].map((Type) => [Type.name, Type]));
const scalars = new Map([
  ['undefined', undefined], ['NaN', NaN], ['Infinity', Infinity], ['-Infinity', -Infinity], ['-0', -0],
]);

export function restore({ value, special = [] }) {
  const box = { value: structuredClone(value) };
  for (const { path, kind } of special) {
    const keys = ['value', ...path], key = keys.pop();
    const parent = keys.reduce((object, k) => {
      if (!Object.hasOwn(object, k)) throw new Error('invalid snapshot path');
      return object[k];
    }, box);
    if (!Object.hasOwn(parent, key)) throw new Error('invalid snapshot key');
    if (kind === 'hole') delete parent[key];
    else if (kind === 'whole') Object.defineProperty(parent[key], WHOLE, { value: true });
    else if (kind === 'null-prototype') Object.setPrototypeOf(parent[key], null);
    else if (scalars.has(kind)) parent[key] = scalars.get(kind);
    else if (typedArrays.has(kind)) parent[key] = typedArrays.get(kind).from(parent[key]);
    else throw new Error(`unknown snapshot annotation ${kind}`);
  }
  return box.value;
}

export function fixedClock() {
  let ticks = 0;
  Object.defineProperty(globalThis, 'performance', {
    // Same 0.1 ms per read as fingerprint, with an integer counter.
    value: { now: () => ++ticks / 10 },
    configurable: true,
    writable: true,
  });
}

export function emptyDirectory(dir) {
  mkdirSync(dir, { recursive: true });
  if (readdirSync(dir).length) throw new Error(`${dir} is not empty`);
}

export function readJSON(path) {
  return JSON.parse(readFileSync(path, 'utf8'));
}

export function writeJSON(path, data) {
  writeFileSync(path, `${JSON.stringify(data)}\n`);
}

export function scenarioFiles(dir) {
  return readdirSync(dir).filter((name) => /^\d+\.json$/.test(name)).sort();
}

export function scenarioID(index) {
  return String(index).padStart(6, '0');
}

export function originName(origin) {
  if (origin.suite === 'test') return `${origin.file} › ${origin.test}`;
  return `${origin.suite}/${origin.family}[${origin.index}]${origin.property ? ` › ${origin.property}` : ''}`;
}

export function originGroup(origin) {
  return origin.suite === 'test' ? origin.file : `${origin.suite}/${origin.family}`;
}

export function readManifest(dir, kind) {
  const manifest = readJSON(join(dir, 'manifest.json'));
  if (manifest.version !== 1 || manifest.kind !== kind) throw new Error(`${dir}: expected a v1 ${kind} folder`);
  const files = scenarioFiles(dir);
  if (manifest.scenarios !== files.length) throw new Error(`${dir}: manifest lists ${manifest.scenarios} scenarios, found ${files.length}`);
  return { manifest, files };
}
