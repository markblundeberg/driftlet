import { join } from 'node:path';
import { pathToFileURL } from 'node:url';

function failure(error) {
  return {
    status: 'refused',
    message: String(error?.message ?? error),
    warnings: error?.warnings ?? error?.details?.warnings ?? [],
  };
}

// A sufficient condition for equilibrium. A zero terminal current by itself says nothing
// about chemical drives, light, or two currents that cancel.
function equilibrium({ def, model }, sol) {
  if (model.ports.length || model.regions.some((r) => r.velocity) ||
      def.bulkReactions?.length || def.interfaces?.some((f) => f?.reactions?.length)) return false;
  const { left, right } = model.contacts;
  if ([left, right].some(({ drive }) => drive.kind !== 'V' || drive.src.value === undefined) ||
      left.drive.src.value !== right.drive.src.value) return false;

  // Check each connected stretch independently. Immobile species can retain a gradient,
  // and two different reservoir levels can drive a flux even at equal terminal voltages.
  return sol.conservation.flatMap(({ species, regions, spectator }) => {
    if (spectator) return [];
    const [lo, hi] = regions;
    const from = model.grid.regionStart[lo], to = model.grid.regionEnd[hi];
    const i = model.species.findIndex(({ name }) => name === species);
    const a = left.species[i], b = right.species[i];
    if (lo === 0 && hi === model.regions.length - 1 && a.type !== 'blocked' && b.type !== 'blocked' &&
        (a.mu !== b.mu || a.offset !== b.offset)) return [];
    for (let k = from; k <= to; k++) if (!(sol.D[species][k] > 0)) return [];
    return [{ species, from, to }];
  });
}

function state(sol) {
  return {
    x: sol.x, region: sol.region, phi: sol.phi, mu: sol.mu,
    time: sol.time, steady: sol.steady, done: sol.done,
    terminalVoltage: sol.terminalVoltage, terminals: sol.terminals,
    charge: sol.charge, conservation: sol.conservation,
  };
}

function branch(result) {
  return {
    terminal: result.terminal, driveKind: result.kind, end: result.end, events: result.events,
    points: result.points.map(({ drive, terminals, stability, solution }) => ({
      drive, terminals, stability, ...(solution && { state: state(solution), warnings: solution.warnings }),
    })),
  };
}

export async function v1Adapter(root) {
  const { Device, FARADAY } = await import(pathToFileURL(join(root, 'src/index.js')).href);
  return {
    create(definition) {
      return new Device(definition);
    },
    call(device, kind, args) {
      if (typeof device[kind] !== 'function') return failure(`1.x adapter: Device has no ${kind}() method`);
      let result;
      try {
        result = device[kind](...args);
      } catch (error) {
        return failure(error);
      }
      const { model } = device;
      const { area } = model.grid;
      const context = { temperature: model.T, currentArea: model.geometry.type === 'planar' ? 1 : Math.max(area[0], area.at(-1)) };
      const output = { status: 'ok', context, warnings: result?.warnings ?? [] };
      if (result?.mu && result?.phi && result?.terminals) {
        const z = new Map(result.species.map(({ name, z }) => [name, z]));
        const contacts = [result.contacts.left, result.contacts.right, ...result.ports];
        const grossCurrent = contacts.reduce((sum, terminal) => sum + Object.entries(terminal.flux).reduce(
          (gross, [name, flux]) => gross + Math.abs(z.get(name) * FARADAY * flux), 0,
        ), 0);
        output.data = { state: state(result) };
        output.checks = {
          grossCurrent,
          equilibrium: result.steady && equilibrium(device, result),
          transient: (kind === 'step' && result.substeps > 0) || (kind === 'advance' && result.steps > 0),
        };
        if (result.converged === false) {
          output.status = 'refused';
          output.message = result.warnings?.join('\n') || `${kind} did not converge`;
        }
      } else if (kind === 'impedance') {
        output.data = { f: result.f, Z: result.Z, impedanceError: result.relError };
      } else if (kind === 'stability') {
        const { verdict, modes, reason } = result;
        output.data = {
          verdict, reason,
          modes: modes.map(({ re, im, error }) => ({ re, im, error })),
        };
        if (verdict === 'undecided' && !modes.length) Object.assign(output, { status: 'refused', message: reason });
      } else if (kind === 'branch') {
        output.data = branch(result);
        if (result.end.startsWith('refused:')) Object.assign(output, { status: 'refused', message: result.end });
      }
      return output;
    },
  };
}
