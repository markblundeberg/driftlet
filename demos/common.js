// Shared by the demo pages: the helpers in ./helpers.js, with levels() and profiles() drawn by
// driftlet's plot.

import { bandDiagram, levelChart } from '../src/plot.js';
import { traces, speciesRole, typeset } from '../src/kit.js';
import { drawings } from './helpers.js';

export { showCode, fitted, isDark, onScreen, jumpTo, jumpPending, fromQuery, pauser, sliceNotation, offThread, latest, asEdit, reach, giver, checksPanel } from './helpers.js';

// (a 2.0 result knows its device: traces() reads the regions' extents, and r.species each species'
// charge, so a name is typeset from it, a charged species absent from r's traces too; a neutral
// keeps its name, digits lowered)
export const { levels, profiles } = drawings({
  bandDiagram,
  levelChart,
  layout: (r) => {
    const tr = traces(r, { standard: false });
    const z = new Map(r.species.map((s) => [s.name, s.z]));
    return {
      regions: tr.regions,
      faces: tr.faces,
      name: (name) => typeset(name, z.get(name) ?? 0),
      role: (name) => speciesRole(r, name),
    };
  },
});
