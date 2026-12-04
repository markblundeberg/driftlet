// Shared by the demo pages that run on driftlet 1.x (src/): the helpers in ./helpers.js, with
// levels() and profiles() drawn by 1.x's plot. A page on 2.0 imports ./common2.js instead.

import { bandDiagram, levelChart } from '../src/plot.js';
import { speciesRole, typeset } from '../src/kit.js';
import { drawings } from './helpers.js';

export { showCode, fitted, onScreen, jumpTo, jumpPending, fromQuery, pauser, sliceNotation } from './helpers.js';

// (a 1.x solution carries its species and its regions, with their extents)
export const { levels, profiles } = drawings({
  bandDiagram,
  levelChart,
  layout: (sol) => ({
    regions: sol.regions,
    faces: sol.regions.slice(1).map((r) => r.x0),
    name: (name) => typeset(name, sol.species.find((sp) => sp.name === name).z),
    role: (name) => speciesRole(sol, name),
  }),
});
