// Convert a potential resolution in RT units into the physical units of the row or cut.
// With compensated levels, unchanged affine differences can still move in their low words.
export const levelFloor = (sensitivity, resolution) => sensitivity * resolution;
export const rowFloor = (gross, sensitivity, rtol, levelTol) => rtol * gross + levelFloor(sensitivity, levelTol);
export const pairResolution = 64 * Number.EPSILON * Number.EPSILON;
