// Counters for the ties prototype's measurements (ties.js): each retry ladder's hits beyond its
// first try, and the factor exchanges made. Plain numbers in one shared object, reset by the
// caller; nothing reads them to decide anything. (Scaffolding: it goes with the prototype's
// decision.)
export const ladders = {
  steadyRetry: 0, // direction(): a factor refused at the first exchange budget, retried
  pencilRetry: 0, // factorPencil (impedance, stability): the same
  tangentRetry: 0, // branch's tangent: a refined solve that stalled, retried at other budgets
  advanceIsland: 0, // advance: a step retried with the island equation
  rampIsland: 0, // steady's ramp: a stall retried with island rows
  newtonIsland: 0, // steady's Newton: a refused direction retried on island rows
  factors: 0, exchanges: 0, // every counted factor, and the slots it exchanged into the border
};
export const resetLadders = () => { for (const k of Object.keys(ladders)) ladders[k] = 0; };
export const countFactor = (op) => { ladders.factors++; ladders.exchanges += op?.diagnostics?.exchanges?.length ?? 0; };
