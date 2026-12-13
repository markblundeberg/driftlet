// Cold solves behind a series resistance where stress's scenario 3a found refusals (refusals-d, from
// checks-harden's list): a cell no steady current passes, behind R, sits at its source; a cell loaded to
// 0 V through R from an open circuit volts away runs down near that open circuit, at the current the
// resistor allows; and where no current can pass, the refusal says the terminal is at its source.
//
// The answers, each by a second route:
// - Nothing passes at a steady state (a blocking plate at the far end, or the terminal's own plate):
//   the current is 0, nothing drops across R, so V = V_s whatever R is, and the state is the cell's held
//   at V_s. Read between two nodes, the terminal's row was the ion fluxes crossing there cancelling,
//   ~1e4 mol/(m²·s) per RT that round to ~1e-12 against 1/R's 2.7e-13 at 1e6 Ω·m², and Newton stalled
//   on a correction of half an RT that was that rounding (bench's cell 13 behind 1e6 and 1e9 Ω·m², cell
//   26 behind 1e9); read across the whole device (or the terminal's own row, the plate its own), the
//   row is the resistor's alone (terminal-cuts.js).
// - A K⁺ contact 4.5 V from its source behind R: its terminal ends at V_oc + η with I·R = V_s − V, and
//   for a small η the cell's own chord resistance R_c (from V_oc to V_oc + 5 mV) gives the current,
//   I ≈ (V_s − V_oc)/(R + R_c), to ~1%. The start floats it to its open circuit from K⁺'s transport into
//   its box; the bulk reactions in that box read A⁻ at its c0 and said −89.9 and −88.9 RT against
//   −173.1, so nothing floated and the first solve from the source lost 218 digits (react 0).
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const made = async (fam, k) => { const { families, hash, rng } = await import('../bench/families.js'); return families[fam](rng(hash(fam) + k)); };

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
  const { internalsOf } = await import('../src/api.js');
  const { atCall } = await import('../src/carry.js');
  const { coldStart } = await import('../src/start.js');
  for (const k of [0, 3, 22]) {
    const { def, plan } = await made('react', k), dev = compile(def), side = plan.side;
    const Voc = ran(dev.solve({ I: { [side]: 0 } }), `react ${k} at I = 0`).terminals[side].V;
    const I5 = ran(dev.solve({ V: { [side]: Voc + 0.005 } }), `react ${k} at V_oc + 5 mV`).terminals[side].current, Rc = 0.005 / I5;
    // (stress's load: 1e3 times the chord at its bias)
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

test('behind R where no steady current can pass, the start stays at the source, the state is the cell held there, and a refusal says so (react 23, its K⁺ blocked from the bath)', async () => {
  const { internalsOf } = await import('../src/api.js');
  const { atCall } = await import('../src/carry.js');
  const { coldStart } = await import('../src/start.js');
  const { def, plan } = await made('react', 23), dev = compile(def), side = plan.side, controls = { V: { [side]: 0 }, R: { [side]: 1e9 } };
  const at = atCall(internalsOf(dev).model, null, controls), model = at.model;
  const start = coldStart(model, model.driveSample(at.controls));
  assert.equal(start.floated, undefined, 'not floated to its open circuit');
  assert.equal(start.u[model.layout.terminalSlot[model.terminals.findIndex((q) => q.name === side)]], 0, 'the start at the source');
  // (held at 0 V, 4.47 V above its open circuit, K⁺Cl⁻ in r1 is ~1e39 mol/m³ as an ideal solution, which it says)
  const r = ran(dev.solve(controls), 'react 23 loaded to 0 V');
  assert.ok(Math.abs(r.terminals[side].V) < 1e-12, `${r.terminals[side].V} V`);
  assert.ok(r.warnings.some((w) => w.code === 'statistics.concentrated'));
  // (a refusal there, the policy's without its retries, says why its V is its source's)
  const { solve } = await import('../src/steady.js'), refused = solve(model, null, at.controls, { identities: false });
  assert.equal(refused.ok, false);
  assert.match(refused.reason, /No steady current can pass 'right': the amount K\+ in r1 changes only by its current, so what it would put in has no way out, and at a steady state nothing drops across its resistance: its V is its source's, 0 V, and this is the device held there/);
});

// An advance behind R from a null start: the device at rest with the terminal open, its plate as c0 left
// it, so V(0) is the V it rests at and the plate charges through R from there (refusals-e). With no c0
// written the start had been the cold guess projected at the floating pass's V (bench's mos 4: −0.0006 V
// 1e-15 s behind 1e6 Ω·m², where it rests at −1.22 V); with a c0 written its pin was the steady state
// behind R, which for a plate no steady current passes is the source (cell 16's plate at 4.3e-5 C/m²
// 1e-12 s in, where ≤ 1e-18 C/m² can have passed R). Second route: a small step δ from the rest, behind
// R = τ/C with C = ΔQ/ΔV from two held solves 1 mV either side, against the RC curve
// V(t) = V_s + (V_rest − V_s)·e^(−t/τ); and cell 16's C against its plate's C in series with the diffuse
// layer's ε/λ_D (Gouy–Chapman at zero charge), a third that needs no solve. The misfit left is the
// capacitance's curvature over δ (mos 4's depletion: 1.0e-3, 3.7e-3, 1.4e-2 of δ at δ = 0.5, 2, 8 mV;
// cell 16's 1.9e-4 at 2 mV).
const plateCharge = (fam, plan) => (fam === 'mos' ? (x) => x.interfaces[plan.gate].displacement : (x) => x.terminals[plan.side].charge);

test('a null start behind R is the device at rest, its terminal open: V(0) the V it rests at, the plate as c0 left it (mos 4, no c0; cell 16, c0 written)', async () => {
  for (const [fam, k] of [['mos', 4], ['cell', 16]]) {
    const { def, plan } = await made(fam, k), dev = compile(def), side = plan.side, Q = plateCharge(fam, plan);
    const rest = ran(dev.solve({ I: { [side]: 0 } }), `${fam} ${k} at I = 0`), V0 = rest.terminals[side].V;
    const R = 1e6, Vs = plan.V, by = 1e-15;
    const r = ran(dev.advance({ by, V: { [side]: Vs }, R: { [side]: R } }), `${fam} ${k}, ${by} s behind ${R} Ω·m²`);
    const { V, current: I } = r.terminals[side];
    assert.ok(Math.abs(V - V0) <= 1e-9, `${fam} ${k}: V ${V} at ${by} s, at rest ${V0}`);
    assert.ok(Math.abs(I * R - (Vs - V)) <= 1e-9 * Math.abs(Vs - V), `${fam} ${k}: I·R ${I * R} V, V_s − V ${Vs - V}`);
    // (what can have passed R by then, |V_s − V_rest|·t/R ~ 1e-21 C/m², is far below this bar; the fault was 1e-5)
    assert.ok(Math.abs(Q(r) - Q(rest)) <= 1e-12, `${fam} ${k}: the plate's charge ${Q(r)} C/m² at ${by} s, ${Q(rest)} at rest`);
  }
});

test('behind R from c0, a small step charges the plate on the RC curve: V_s + (V_rest − V_s)·e^(−t/RC), C read from the device (mos 4, cell 16; cell 16\'s C by Gouy–Chapman too)', async () => {
  const { EPS0, GAS_CONSTANT, FARADAY } = await import('../src/index.js');
  const { IONS } = await import('../src/kit.js');
  for (const [fam, k, tau, dV, bar] of [['mos', 4, 1e-6, 5e-4, 3e-3], ['cell', 16, 1e-2, 2e-3, 1e-3]]) {
    const { def, plan, params } = await made(fam, k), dev = compile(def), side = plan.side, Q = plateCharge(fam, plan);
    const V0 = ran(dev.solve({ I: { [side]: 0 } }), `${fam} ${k} at I = 0`).terminals[side].V;
    const up = ran(dev.solve({ V: { [side]: V0 + 1e-3 } }), 'held +1 mV'), down = ran(dev.solve({ V: { [side]: V0 - 1e-3 } }), 'held −1 mV');
    const C = Math.abs(Q(up) - Q(down)) / 2e-3;
    if (fam === 'cell') {
      // (the plate's C in series with the diffuse layer's ε/λ_D at zero charge; the electrolyte's own
      // resistance, ~3e-6 Ω·m², is 2.5e-5 of R)
      const RT = GAS_CONSTANT * def.T, I = 0.5 * params.names.reduce((t, n) => t + IONS[n].z * IONS[n].z * params.c[n], 0);
      const lambda = Math.sqrt((params.epsr * EPS0 * RT) / (2 * FARADAY * FARADAY * I)), Cd = (params.epsr * EPS0) / lambda;
      const Cgc = 1 / (1 / def.contacts.right.capacitance.C + 1 / Cd);
      assert.ok(Math.abs(C / Cgc - 1) < 1e-2, `cell 16: C ${C} F/m² from the device, ${Cgc} by Gouy–Chapman in series with the plate`);
    }
    const R = tau / C, Vs = V0 + dV, times = [0.1, 0.5, 1, 2, 3].map((f) => f * tau);
    const r = ran(dev.advance({ by: 3 * tau, V: { [side]: Vs }, R: { [side]: R }, record: { times } }), `${fam} ${k} behind ${R} Ω·m²`);
    const { t, terminals } = r.trace;
    assert.ok(Math.abs(terminals[side].V[0] - V0) <= 1e-6 * dV, `${fam} ${k}: V(0) ${terminals[side].V[0]}, at rest ${V0}`);
    for (let j = 1; j < t.length; j++) {
      const rc = Vs + (V0 - Vs) * Math.exp(-t[j] / tau);
      assert.ok(Math.abs(terminals[side].V[j] - rc) <= bar * dV, `${fam} ${k}: V(${t[j]}) ${terminals[side].V[j]}, the RC curve ${rc} (${((terminals[side].V[j] - rc) / dV).toExponential(2)} of the step)`);
    }
  }
});

// (a guard) A terminal behind R that stores nothing (a strictly neutral bath-to-bath cell with a c0) has
// no charge to keep: its V is algebraic, on its load line at once. Pinned at the open rest, 1.2e-10 V off
// that line, the first steps stalled at 1e-17 s (cell 12); its pin stays the steady state behind R.
test('behind R from c0, a terminal that stores nothing starts on its load line (cell 12, strictly neutral, bath to bath)', async () => {
  const { def, plan } = await made('cell', 12), dev = compile(def), side = plan.side, R = 1e6;
  const r = ran(dev.advance({ by: 1e-15, V: { [side]: plan.V }, R: { [side]: R } }), 'cell 12, 1e-15 s behind 1e6 Ω·m²');
  const steady = ran(dev.solve({ V: { [side]: plan.V }, R: { [side]: R } }), 'cell 12 steady behind R');
  assert.ok(Math.abs(r.terminals[side].V - steady.terminals[side].V) <= 1e-15, `cell 12: V ${r.terminals[side].V} at 1e-15 s, ${steady.terminals[side].V} steady`);
});

// A terminal no steady current can pass (facts.js forcedCurrent) reads 0 at a steady state, exactly: the
// conserved amount its charge enters stands still, so its current does. react 10 held at 0 V, 4.47 V above
// its open circuit, puts K⁺Cl⁻ at 1.1e39 mol/m³ in r1 as an ideal solution (said twice, statistics.
// concentrated), and its K⁺ contact's supplies summed to −5.6e7 A/m², their held box's balance at fluxes
// of that size: a current printed as an answer where there is none. Held 1 V above its open circuit here
// (21 iterations on node 22 and 24, its supply ~1e-25, rounding still): at 0 V the solve itself is a knife
// edge, ok on node 22 and stalled on 24 and 26 (CI on 033b412). Second route: check's own ledger calls
// that supply round-off (below 1e-10 of what the K⁺ channels carry one way). A terminal that passes a
// steady current (react 0 near its open circuit) still reads F·Σ z·its supplies.
test('a terminal no steady current can pass reads 0 at a steady state, not its supplies\' rounding (react 10 held 1 V above its open circuit); one that passes reads its supplies (react 0)', async () => {
  const { internalsOf } = await import('../src/api.js');
  const { forcedCurrent } = await import('../src/facts.js');
  const { check } = await import('../src/kit.js');
  const { FARADAY } = await import('../src/index.js');
  const { def, plan } = await made('react', 10), dev = compile(def), side = plan.side;
  const Voc10 = ran(dev.solve({ I: { [side]: 0 } }), 'react 10 at I = 0').terminals[side].V;
  const r = ran(dev.solve({ V: { [side]: Voc10 + 1 } }), 'react 10 held 1 V above its open circuit');
  const model = internalsOf(dev).model, t = model.terminals.findIndex((q) => q.name === side);
  assert.ok(forcedCurrent(model.layout, model.facts, model.drive().terminalKinds, t), 'no steady current can pass it');
  assert.equal(r.terminals[side].current, 0);
  assert.equal(r.warnings.filter((w) => w.code === 'statistics.concentrated').length, 2, 'the ideal solution said to mean nothing there');
  const raw = r.terminals[side].supply['K+'];
  assert.ok(raw !== 0 && Number.isFinite(raw), `its supply ${raw} mol/(m²·s), the reading that was printed (×F: ${raw * FARADAY} A/m²)`);
  const ledgers = check(r, { refine: false }).items.find((i) => i.name === 'balance').details.ledgers.filter((l) => l.species === 'K+' && l.terms.some((x) => x.what === `${side} contact`));
  assert.ok(ledgers.length > 0 && ledgers.every((l) => !l.moving && Math.abs(raw) < 1e-10 * l.gross), `check's K⁺ ledger: ${JSON.stringify(ledgers.map((l) => ({ moving: l.moving, gross: l.gross })))}`);
  const { def: def0, plan: plan0 } = await made('react', 0), dev0 = compile(def0);
  const Voc = ran(dev0.solve({ I: { [plan0.side]: 0 } }), 'react 0 at I = 0').terminals[plan0.side].V;
  const r0 = ran(dev0.solve({ V: { [plan0.side]: Voc + 0.005 } }), 'react 0 at V_oc + 5 mV').terminals[plan0.side];
  const zs = { 'K+': 1, 'Na+': 1, 'Cl-': -1 }, sum = Object.entries(r0.supply).reduce((q, [n, s]) => q + FARADAY * (zs[n] ?? NaN) * s, 0);
  assert.ok(r0.current !== 0 && Math.abs(r0.current - sum) <= 1e-9 * Math.abs(sum), `react 0: ${r0.current} A/m², F·Σ z·supply ${sum}`);
});
