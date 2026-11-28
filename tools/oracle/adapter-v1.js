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

// The scales the invariants are resolved to, in the readouts' units (per m², or totals through a
// cross-section). Each is a sum of magnitudes, so round-off in the quantities it sums is a fixed
// small fraction of it, whatever cancels in the net. (Read off the 1.x solver's own arrays.)
function scales({ model, solver }, sol, FARADAY, EPS0) {
  const { species, regions, materials, grid } = model, { vol, area } = grid, n = solver.n;
  const c = solver.c, F = FARADAY;
  // naturalCurrent: what the charged species could carry, |z|F·A·D·c_max/L at its largest over the
  // regions (the kit's check() scale; a current at rest is round-off in it). Not through a
  // metal: its current is as precise as what feeds it, and its conductance (σ V_T/L, 5e13 A/m² for
  // 20 nm of gold) is no measure of its round-off. So a device of metals and dielectrics has none.
  const naturalCurrent = Math.max(0, ...species.map(({ name, z }, i) => Math.max(0, ...regions.map((reg, r) => {
    const mat = materials[reg.material], A = Math.max(...area.subarray(grid.regionStart[r], grid.regionEnd[r] + 1));
    if (mat.conductor || !mat.present[i] || !(mat.D[i] > 0) || z === 0) return 0;
    let cmax = 0;
    for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) if (Number.isFinite(sol.c[name][g])) cmax = Math.max(cmax, sol.c[name][g]);
    const D = reg.grade?.[i]?.D ? Math.max(...reg.grade[i].D.values) : mat.D[i];
    return Math.abs(z) * F * A * D * cmax / reg.length;
  }))));
  // chargeScale: every stored charge a transient's currents are differences of. Each box's charge
  // by species (|z|F c vol, a metal's excess included), each segment's displacement at its round-off
  // (ε A (|φ_L| + |φ_R|)/h: the difference of two potentials over a cell can't resolve better), each
  // face's displacement, sheet and diffuse charge, each plate's and port's.
  let chargeScale = 0;
  for (let g = 0; g < vol.length; g++) {
    for (let i = 0; i < n; i++) {
      const ci = c[g * n + i];
      if (Number.isFinite(ci)) chargeScale += Math.abs(species[i].z) * F * vol[g] * Math.abs(ci);
    }
  }
  for (let g = 0; g + 1 < sol.x.length; g++) {
    const h = sol.x[g + 1] - sol.x[g], pL = sol.phi[g], pR = sol.phi[g + 1];
    if (h > 0 && Number.isFinite(pL) && Number.isFinite(pR)) {
      chargeScale += solver.segEpsr[g] * EPS0 * (area[g] + area[g + 1]) / 2 * (Math.abs(pL) + Math.abs(pR)) / h;
    }
  }
  const Amax = Math.max(...area), abs = (x) => (Number.isFinite(x) ? Math.abs(x) : 0);
  for (const f of sol.interfaces ?? []) {
    chargeScale += Amax * (abs(f?.D) + abs(f?.sheetCharge) + abs(f?.diffuse?.left?.charge) + abs(f?.diffuse?.right?.charge));
  }
  for (const p of [sol.plates?.left, sol.plates?.right, ...(sol.ports ?? [])]) chargeScale += abs(p?.charge);
  // amountScale, per conservation stretch: Σ|c| vol over its nodes and what its diffuse layers hold,
  // the gross amount (a floating metal's excess electrons are ±σ/F at its two faces, netting ~0).
  const amountScale = solver.stretches.map((st) => {
    let s = 0;
    for (let g = st.nodes[0]; g <= st.nodes[1]; g++) s += vol[g] * abs(c[g * n + st.species]);
    solver.diffList.forEach((dl, k) => {
      if (dl.g >= st.nodes[0] && dl.g <= st.nodes[1]) s += area[dl.g] * abs(solver.gam[k * n + st.species]);
    });
    return s;
  });
  return { naturalCurrent, chargeScale, amountScale };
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
  const { EPS0 } = await import(pathToFileURL(join(root, 'src/constants.js')).href);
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
        // Each terminal's species currents, summed in magnitude: the flows its net current is of.
        const names = ['left', 'right', ...result.ports.map(({ name }) => name)];
        const contacts = [result.contacts.left, result.contacts.right, ...result.ports];
        const terminalGross = Object.fromEntries(contacts.map((terminal, k) => [names[k], Object.entries(terminal.flux).reduce(
          (gross, [name, flux]) => gross + Math.abs(z.get(name) * FARADAY * flux), 0,
        )]));
        const grossCurrent = Object.values(terminalGross).reduce((sum, gross) => sum + gross, 0);
        output.data = { state: state(result) };
        const transient = (kind === 'step' && result.substeps > 0) || (kind === 'advance' && result.steps > 0);
        output.checks = {
          grossCurrent,
          terminalGross,
          ...scales(device, result, FARADAY, EPS0),
          equilibrium: result.steady && equilibrium(device, result),
          transient,
          ...(transient && { dt: device.solver.lastDt }),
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
