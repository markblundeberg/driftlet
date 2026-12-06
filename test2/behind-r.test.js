// Cold solves behind a series resistance where stress2's scenario 3a found refusals (refusals-d, from
// checks-harden's list): a cell no steady current passes, behind R, sits at its source; a cell loaded to
// 0 V through R from an open circuit volts away runs down near that open circuit, at the current the
// resistor allows; and where no current can pass, the refusal says the terminal is at its source.
//
// The answers, each by a second route:
// - Nothing passes at a steady state (a blocking plate at the far end, or the terminal's own plate):
//   the current is 0, nothing drops across R, so V = V_s whatever R is, and the state is the cell's held
//   at V_s. Read between two nodes, the terminal's row was the ion fluxes crossing there cancelling,
//   ~1e4 mol/(m²·s) per RT that round to ~1e-12 against 1/R's 2.7e-13 at 1e6 Ω·m², and Newton stalled
//   on a correction of half an RT that was that rounding (bench2's cell 13 behind 1e6 and 1e9 Ω·m², cell
//   26 behind 1e9); read across the whole device (or the terminal's own row, the plate its own), the
//   row is the resistor's alone (terminal-cuts.js).
// - A K⁺ contact 4.5 V from its source behind R: its terminal ends at V_oc + η with I·R = V_s − V, and
//   for a small η the cell's own chord resistance R_c (from V_oc to V_oc + 5 mV) gives the current,
//   I ≈ (V_s − V_oc)/(R + R_c), to ~1%. The start floats it to its open circuit from K⁺'s transport into
//   its box; the bulk reactions in that box read A⁻ at its c0 and said −89.9 and −88.9 RT against
//   −173.1, so nothing floated and the first solve from the source lost 218 digits (react 0).
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const made = async (fam, k) => { const { families, hash, rng } = await import('../bench2/families.js'); return families[fam](rng(hash(fam) + k)); };

test('a cell no steady current passes sits at its source behind any R, the state the cell\'s held there: cell 13 (a blocking far plate) and 26 (its own plate)', async () => {
  for (const k of [13, 26]) {
    const { def, plan } = await made('cell', k), dev = compile(def), side = plan.side, Vs = plan.V;
    const held = ran(dev.solve({ V: { [side]: Vs } }), `cell ${k} held at ${Vs} V`);
    for (const R of [1e3, 1e6, 1e9]) {
      const r = ran(dev.solve({ V: { [side]: Vs }, R: { [side]: R } }), `cell ${k} behind ${R} Ω·m²`);
      const { V, current: I } = r.terminals[side];
      assert.ok(Math.abs(V - Vs) <= 1e-12, `cell ${k}, R ${R}: V ${V} against the source's ${Vs}`);
      assert.ok(Math.abs(I) * R <= 1e-12, `cell ${k}, R ${R}: I ${I} A/m², I·R ${I * R} V`);
      for (const name of Object.keys(held.c)) {
        const a = r.c[name], b = held.c[name];
        for (let g = 0; g < a.length; g++) assert.ok(Math.abs(a[g] - b[g]) <= 1e-9 * Math.max(Math.abs(b[g]), 1e-30), `cell ${k}, R ${R}: ${name} at node ${g}, ${a[g]} behind R, ${b[g]} held`);
      }
      assert.ok(r.diagnostics.iterations <= 25, `cell ${k}, R ${R}: ${r.diagnostics.iterations} iterations (held: ${held.diagnostics.iterations})`);
    }
  }
});

test('a K⁺ cell loaded to 0 V through R from its open circuit 4.5 V away: near V_oc, at the current R allows, its start floated there by transport (react 0, 3, 22)', async () => {
  const { internalsOf } = await import('../src2/api.js');
  const { atCall } = await import('../src2/carry.js');
  const { coldStart } = await import('../src2/start.js');
  for (const k of [0, 3, 22]) {
    const { def, plan } = await made('react', k), dev = compile(def), side = plan.side;
    const Voc = ran(dev.solve({ I: { [side]: 0 } }), `react ${k} at I = 0`).terminals[side].V;
    const I5 = ran(dev.solve({ V: { [side]: Voc + 0.005 } }), `react ${k} at V_oc + 5 mV`).terminals[side].current, Rc = 0.005 / I5;
    // (stress2's load: 1e3 times the chord at its bias)
    const R = 1e3 * Rc, controls = { V: { [side]: 0 }, R: { [side]: R } };
    const at = atCall(internalsOf(dev).model, null, controls), model = at.model;
    const start = coldStart(model, model.driveSample(at.controls));
    const V0 = start.u[model.layout.terminalSlot[model.terminals.findIndex((q) => q.name === side)]] * model.VT;
    assert.ok(Math.abs(V0 - Voc) < 1e-3, `react ${k}: the start puts it at ${V0} V, its open circuit ${Voc}`);
    const r = ran(dev.solve(controls), `react ${k} loaded through ${R} Ω·m²`);
    const { V, current: I } = r.terminals[side];
    assert.ok(Math.abs(I * R - (0 - V)) <= 1e-9 * Math.abs(V), `react ${k}: I·R ${I * R} V, V_s − V ${-V}`);
    const twin = ran(dev.solve({ V: { [side]: V } }), `react ${k} held at ${V} V`).terminals[side].current;
    assert.ok(Math.abs(twin - I) <= 1e-6 * Math.abs(I), `react ${k}: ${I} A/m² behind R, ${twin} held at its V`);
    const linear = -Voc / (R + Rc);
    assert.ok(Math.abs(I / linear - 1) < 0.01, `react ${k}: ${I} A/m² against (V_s − V_oc)/(R + R_c) = ${linear}`);
    assert.ok(r.diagnostics.iterations <= 12, `react ${k}: ${r.diagnostics.iterations} iterations`);
  }
});

test('behind R where no steady current can pass, the start stays at the source, and a refusal says the terminal is the cell held there (react 23, its K⁺ blocked from the bath)', async () => {
  const { internalsOf } = await import('../src2/api.js');
  const { atCall } = await import('../src2/carry.js');
  const { coldStart } = await import('../src2/start.js');
  const { def, plan } = await made('react', 23), dev = compile(def), side = plan.side, controls = { V: { [side]: 0 }, R: { [side]: 1e9 } };
  const at = atCall(internalsOf(dev).model, null, controls), model = at.model;
  const start = coldStart(model, model.driveSample(at.controls));
  assert.equal(start.floated, undefined, 'not floated to its open circuit');
  assert.equal(start.u[model.layout.terminalSlot[model.terminals.findIndex((q) => q.name === side)]], 0, 'the start at the source');
  const r = dev.solve(controls);
  // (held at 0 V, 4.47 V above its open circuit, K⁺Cl⁻ in r1 would be ~1e39 mol/m³ as an ideal solution:
  // the held cell refuses too, and so does this, saying why its V is its source's)
  assert.equal(r.ok, false);
  assert.match(r.reason, /No steady current can pass 'right': the amount K\+ in r1 changes only by its current, so what it would put in has no way out, and at a steady state nothing drops across its resistance: its V is its source's, 0 V, and this is the device held there/);
});

// (a guard) Advance's start at t = 0 (the seeds start) still floats a terminal no steady current passes:
// its open circuit there is its uncharged plate. Started at its source instead, bench2's mos 4, a gate
// behind 1e6 Ω·m² (RC ≈ 2.5e4 s), read 1.789 V, the source, 1e-15 s in, where the 0.04 C/m² that takes
// can't have passed R, and its 1 µs advance took 2,273 steps for 823.
test('advance\'s start at t = 0 floats a gate behind R, as before: not charged to its source (mos 4)', async () => {
  const { internalsOf } = await import('../src2/api.js');
  const { atCall } = await import('../src2/carry.js');
  const { coldStart } = await import('../src2/start.js');
  const { def, plan } = await made('mos', 4), dev = compile(def), side = plan.side, controls = { V: { [side]: plan.V }, R: { [side]: 1e6 } };
  const at = atCall(internalsOf(dev).model, null, controls), model = at.model;
  assert.equal(coldStart(model, model.driveSample(at.controls), { seeds: true }).floated, true);
  const r = ran(dev.advance({ by: 1e-15, ...controls }), 'mos 4, 1e-15 s behind R');
  assert.ok(plan.V - r.terminals[side].V > 1, `V ${r.terminals[side].V} at 1e-15 s, the source ${plan.V}`);
});
