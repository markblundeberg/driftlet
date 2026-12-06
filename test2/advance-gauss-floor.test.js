// Transients whose steps stalled at femtoseconds on Newton's rounding floor: three stress2 draws on
// coarser grids (bench2/stress.js cell 8, junction 39 and junction 18; their full-size cases are in
// stress.json). On a device 1e5–1e6 Debye lengths long, its boxes up to 1e4 of them wide, the absolute
// Gauss row rounds at ε_mach of a box's charge F·Σ|z|c·Δx, and at steps far below ε/σ that rounding moves
// the mode that shifts φ and each level by z·δ at fixed amounts, held by ε alone, by ε_mach·Δx·ℓ/λ_D²
// thermal units (ℓ the distance to the held end): 4e-7–4e-6 RT here, over the floor exit's 3.2e-7. Every
// row passed at 1e-4–1e-3 of its floor, Newton's correction sat constant for 23 iterations, and each step
// was a coin flip; the stall stop refused at t ~ 1e-11 s with steps of 1e-15 s, 1e-5 of ε/σ. Gauss's
// stable form (its change over the step, the start's residual carried) now takes such a step once the
// rows pass four iterations running, or once a converged step's storage audit fails, and the next steps
// take it first. Before: each of these refused, "stalled at t=…".
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { check, ramp } from '../src2/kit.js';
import { EPS0, FARADAY, GAS_CONSTANT } from '../src2/constants.js';

const water = (species) => ({
  species: Object.entries(species).map(([name, s]) => ({ name, z: s.z, cRef: 1000 })),
  materials: { water: { epsr: 78.3, species: Object.fromEntries(Object.entries(species).map(([name, s]) => [name, { D: s.D, mu0: s.mu0 }])), T: 300, mu0T: 298.15 } },
});
const ions = {
  'Na+': { z: 1, D: 1.3993330231115009e-9, mu0: -261905 },
  'K+': { z: 1, D: 2.052844622360725e-9, mu0: -283270 },
  'Zn2+': { z: 2, D: 7.374296216247264e-10, mu0: -147060 },
  'Cl-': { z: -1, D: 2.1315177683377585e-9, mu0: -131228 },
  'OH-': { z: -1, D: 5.273e-9, mu0: -157244 },
  'NO3-': { z: -1, D: 1.995150981977567e-9, mu0: -111250 },
  'SO42-': { z: -2, D: 1.1171586728738744e-9, mu0: -744530 },
};
const pick = (...names) => Object.fromEntries(names.map((n) => [n, ions[n]]));
// every item of the kit's check (each species' ledger, the second law, a stepped state's conserved
// amounts) passes: a second route, from the compiled channels, to what the steps say
function checked(r) {
  assert.ok(r.ok, r.reason);
  const bad = check(r, { refine: false }).items.filter((it) => it.ok === false);
  assert.deepEqual(bad.map((it) => `${it.name}: ${it.summary}`), []);
}

// stress2 cell 8 on the test's grid (72 nodes): NaCl with OH⁻ against a blocking electrode, at rest
function cell8() {
  const c = { 'Na+': 691.5191266761378, 'Cl-': 489.89919448202335, 'OH-': 201.61993219411457 }, L = 0.0008758290756896417, C = 0.03901802932435284, dV = 0.06206241282983683;
  const def = {
    T: 300, library: [water(pick('Na+', 'Cl-', 'OH-'))],
    regions: [{ name: 'cell', material: 'water', length: L, c0: { ...c } }],
    contacts: { left: { bath: { c: { ...c }, reference: 'Cl-' }, V: 0 }, right: { V: 0, capacitance: { C, zeroCharge: 0 } } },
    grid: { hmin: 1e-9, hmax: 4e-5, ratio: 1.5 },
  };
  const dev = compile(def), rest = dev.solve({ V: { right: 0 } });
  assert.ok(rest.ok, rest.reason);
  return { c, L, C, dV, dev, rest };
}

// At 10⁶ s the clock lies in [2¹⁹, 2²⁰), so binary64's next time is 2⁻³³ s away.
const lateTime = 1e6, clockUlp = 2 ** -33;

test('clock span: positive by that rounds to zero refuses with or without a new drive', () => {
  const { dev, rest, dV } = cell8(), from = { ...rest.state, time: lateTime }, by = 1e-11;
  assert.equal(lateTime + by, lateTime);
  for (const drive of [{}, { V: { right: dV } }]) {
    const r = dev.advance({ from, by, ...drive });
    assert.equal(r.ok, false);
    assert.match(r.reason, /by.*1e-11 s.*t=1000000 s.*rounds to 0 s.*clock resolution/);
    assert.ok(r.reason.includes(`${clockUlp} s`), r.reason);
    assert.match(r.reason, /retime\(r, 0\)/);
    assert.equal(r.diagnostics.accepted, 0);
    assert.throws(() => r.state, { name: 'ResultError' });
  }
});

test('clock span: a grossly rounded by refuses before integrating the wrong part of the dielectric relaxation', () => {
  const { dev, rest, dV } = cell8(), from = { ...rest.state, time: lateTime };
  const rtol = 1e-8, atol = 1e-7, by = 0.6 * clockUlp, V = { right: dV };
  const reached = lateTime + by - lateTime;
  assert.equal(reached, clockUlp);
  // The two runs near zero resolve both durations at a tighter tolerance. On the late clock,
  // the extra 2/3 of the requested span moves φ by over 300 times its call-scale tolerance.
  const ref = (by) => {
    const r = dev.advance({ from: rest, by, V, rtol: 1e-10 });
    assert.ok(r.ok, r.reason);
    return r.phi;
  };
  const asked = ref(by), rounded = ref(reached), VT = GAS_CONSTANT * 300 / FARADAY;
  const error = Math.max(...rounded.map((v, i) => Math.abs(v - asked[i]))) / VT;
  assert.ok(error > 300 * (rtol + atol), `the endpoint's φ moved by ${error} RT`);
  // A small retry budget keeps the pre-fix adaptive call short. The refusal must precede stepping.
  const r = dev.advance({ from, by, V, rtol, numerics: { maxAttempts: 8 } });
  assert.equal(r.ok, false);
  assert.match(r.reason, /by.*66\.7%.*clock resolution/);
  assert.ok(r.reason.includes(`${by} s`) && r.reason.includes(`${reached} s`), r.reason);
  assert.equal(r.diagnostics.rejected, 0);
  const down = dev.advance({ from, by: 1.4 * clockUlp, rtol });
  assert.equal(down.ok, false);
  assert.match(down.reason, /28\.6%.*clock resolution/);
  for (const by of [clockUlp, 0.9995 * clockUlp, 1e-3]) {
    const ordinary = dev.advance({ from, by, rtol });
    assert.ok(ordinary.ok, ordinary.reason);
    assert.equal(ordinary.state.time, lateTime + by);
  }
});

test('clock trace: absolute to and record times can only distinguish representable instants', () => {
  const { dev, rest, dV } = cell8(), from = { ...rest.state, time: lateTime };
  const to = lateTime + 1e-11, next = lateTime + clockUlp, V = { right: dV };
  const intendedZero = dev.advance({ from, by: 0, V });
  const absoluteZero = dev.advance({ from, to, V });
  assert.ok(absoluteZero.ok, absoluteZero.reason);
  assert.equal(absoluteZero.state.time, lateTime);
  assert.deepEqual(absoluteZero.impulses, intendedZero.impulses);
  // (a record time that rounds to the call's start is its row 0's: skipped, as every time outside the
  // call's span is, so a frame loop passes one grid; refused before)
  const sameTime = dev.advance({ from, to: next, record: { times: [to] } });
  assert.ok(sameTime.ok, sameTime.reason);
  assert.deepEqual(sameTime.trace.t, [lateTime, next]);
  const nextTime = dev.advance({ from, to: next, record: { times: [next] } });
  assert.ok(nextTime.ok, nextTime.reason);
  assert.deepEqual(nextTime.trace.t, [lateTime, next]); // (row 0, the call's start)
});

test('clock trace: every refuses spacing lost to the clock but keeps distinct grid points near the end', () => {
  const { dev, rest } = cell8(), from = { ...rest.state, time: lateTime };
  const to = lateTime + 3 * clockUlp;
  const tooFine = dev.advance({ from, to, record: { every: 1e-11 } });
  assert.equal(tooFine.ok, false);
  assert.match(tooFine.reason, /record\.every.*1e-11 s.*t=1000000 s.*clock resolution/);
  const r = dev.advance({ from, to, record: { every: clockUlp } });
  assert.ok(r.ok, r.reason);
  assert.deepEqual(r.trace.t, [lateTime, lateTime + clockUlp, lateTime + 2 * clockUlp, to]);
});

test('clock trace: near-edge requests coalesce on the left of the jump, and the end keeps its own reading', () => {
  const { dev, rest, dV } = cell8(), from = { ...rest.state, time: lateTime };
  const edge = lateTime + 2 * clockUlp, to = lateTime + 4 * clockUlp;
  const wave = { t: [edge, edge], values: [0, dV] };
  const r = dev.advance({ from, to, V: { right: wave }, step: clockUlp,
    record: { times: [edge - clockUlp, edge, edge + clockUlp] } });
  assert.ok(r.ok, r.reason);
  assert.equal(r.state.time, to);
  assert.deepEqual(r.trace.t, [lateTime, edge, to]);
  assert.deepEqual(r.trace.terminals.right.V, [0, 0, dV]);
  assert.deepEqual(r.impulses.map((p) => p.time), [edge]);
});

test('a step on a salt cell against a blocking electrode: the bulk\'s ohmic current, from a steady start', () => {
  // (stress2 cell 8: started from a steady solve, not from seeds, so its start was not the cause)
  const { c, L, C, dV, dev, rest } = cell8();
  // Far past ε/σ (6.0e-11 s) and far inside the RC time, the current is the bulk's, ΔV·σ/L, decaying as
  // e^(−t/τ), τ = (L/σ)·C_s with C_s the electrode's C in series with the diffuse layer's ε/λ_D
  const RT = GAS_CONSTANT * 300, eps = 78.3 * EPS0, z = { 'Na+': 1, 'Cl-': -1, 'OH-': -1 };
  const sigma = ((FARADAY * FARADAY) / RT) * Object.keys(c).reduce((t, n) => t + z[n] * z[n] * ions[n].D * c[n], 0);
  const lambda = Math.sqrt((eps * RT) / (FARADAY * FARADAY * Object.keys(c).reduce((t, n) => t + z[n] * z[n] * c[n], 0)));
  const tau = (L / sigma) / (1 / C + lambda / eps);
  for (const t of [1e-9, 1e-8]) {
    const a = dev.advance({ from: rest, V: { right: dV }, by: t });
    checked(a);
    const expected = (dV * sigma / L) * Math.exp(-t / tau);
    // (measured 3.7e-5 and 8e-6 off; e^(−t/τ) itself is 0.99966 and 0.99658)
    assert.ok(Math.abs(a.terminals.right.current / expected - 1) < 1e-4, `${a.terminals.right.current} A/m² at ${t} s, analytic ${expected}`);
    // (its jump to dV enters the stable form, and its steps keep it: none stalls to be retried)
    assert.ok(a.diagnostics.gaussFirst >= 1 && !a.diagnostics.gaussFirstFallbacks, 'the steps take Gauss\'s stable form');
  }
});

test('a tight call through the stable form keeps its promise: twin starts agree, and each is within it of a far tighter run', () => {
  // The review of 3 Dec (2.0/review-dec3, F1): the stable form read F(x₀) + ΔF, the start's absolute
  // row added back, with that evaluation's rounding in it, so each step re-injected one rounding of the
  // absolute row, the 4e-7–4e-6 RT Newton had stalled on. Five starts differing by 1e-16 RT in the low
  // words (half a rounding unit of a box's charge, which the cell forgets in ε/σ = 6.0e-11 s, 16 times
  // over by 1 ns) ended up to 7.1e-6 RT apart at rtol 1e-6, whose promise is (rtol + atol) RT = 1.1e-6
  // RT a potential, and 5.5e-6 RT from the run at rtol 1e-9: outside it, ok. With the start's residual
  // carried (ΔF alone, as beside a conductor), 9.1e-9 apart and 8.7e-9 from it.
  const { dV, dev, rest } = cell8();
  const VT = (GAS_CONSTANT * 300) / FARADAY, call = { by: 1e-9, V: { right: dV } };
  const runs = [0, 1, 2, 3, 4].map((seed) => {
    let s = 12345 + seed;
    const rnd = () => { s = (s * 1103515245 + 12345) % 2147483648; return s / 2147483648 - 0.5; };
    const from = seed === 0 ? rest.state : { ...rest.state, uLo: Float64Array.from(rest.state.uLo, (v) => v + 1e-16 * rnd()) };
    const a = dev.advance({ from, ...call, rtol: 1e-6 });
    assert.ok(a.ok, a.reason);
    assert.ok(a.diagnostics.gaussFirst >= 1, 'the call goes through the stable form');
    return a;
  });
  const reference = dev.advance({ from: rest.state, ...call, rtol: 1e-9 });
  assert.ok(reference.ok, reference.reason);
  const apart = (a, b) => Math.max(...a.phi.map((p, i) => Math.abs(p - b.phi[i]) / VT));
  let twins = 0, off = 0;
  for (const a of runs) {
    off = Math.max(off, apart(a, reference));
    for (const b of runs) twins = Math.max(twins, apart(a, b));
  }
  // (a tenth of the promise, 1.1e-7 RT, for each)
  assert.ok(twins < 1.1e-7 && off < 1.1e-7, `twins ${twins.toExponential(2)} RT apart, ${off.toExponential(2)} RT from the tighter run`);
});

test('a voltage jump keeps the twins together: its projection and the steps after it carry the start\'s Gauss residual', () => {
  // (2.0/review-dec3c's F2: the jump's projection solved every Gauss row absolutely, so it repaired the
  // sample's residual, a rounding of a box's charge, and moved the mode held by ε alone by up to 1.3e-5 RT;
  // the steps after it forgot that at ε/σ, 6.0e-11 s here. A first call from rest, its jump to dV and 10 ps:
  // twins 1e-16 RT apart came out 1.14e-5 RT apart at rtol 1e-8 and 1e-6, 100× and 10× the promise, ok and
  // silent. A jump of 1e-12 V (4e-11 RT) at 9.9 ns, the steps already in the stable form, 0.1 ns before the
  // end: 1.38e-6 apart. Now each Gauss row the jump keeps is its change from the sample before, as in the
  // stable form, and the steps after it take that form: 1.7e-14 and 8.6e-15 RT apart, each within 1e-11 RT
  // of the run at rtol 1e-10; 2.0/dec3c-advance)
  const { dV, dev, rest } = cell8();
  const VT = (GAS_CONSTANT * 300) / FARADAY, apart = (a, b) => Math.max(...a.phi.map((p, i) => Math.abs(p - b.phi[i]) / VT));
  const starts = [0, 1, 2, 3, 4].map((seed) => {
    let s = 12345 + seed;
    const rnd = () => { s = (s * 1103515245 + 12345) % 2147483648; return s / 2147483648 - 0.5; };
    return seed === 0 ? rest.state : { ...rest.state, uLo: Float64Array.from(rest.state.uLo, (v) => v + 1e-16 * rnd()) };
  });
  const legs = {
    'from rest, 10 ps': (from, rtol) => dev.advance({ from, V: { right: dV }, to: 1e-11, rtol }),
    'a 1e-12 V jump at 9.9 ns': (from, rtol) => {
      const a = dev.advance({ from, V: { right: dV }, to: 9.9e-9, rtol });
      assert.ok(a.ok, a.reason);
      return dev.advance({ from: a.state, V: { right: dV + 1e-12 }, to: 1e-8, rtol });
    },
  };
  for (const [what, leg] of Object.entries(legs)) {
    const reference = leg(rest.state, 1e-10);
    assert.ok(reference.ok, reference.reason);
    for (const rtol of [1e-8, 1e-6]) {
      const runs = starts.map((from) => leg(from, rtol));
      let twins = 0, off = 0;
      for (const a of runs) {
        assert.ok(a.ok, a.reason);
        off = Math.max(off, apart(a, reference));
        for (const b of runs) twins = Math.max(twins, apart(a, b));
      }
      // (twins: a tenth of rtol 1e-8's promise, (rtol + atol) RT = 1.1e-7 RT; each against the tighter run,
      // a tenth of its own)
      assert.ok(twins < 1.1e-8 && off < 0.1 * (rtol + 1e-7), `${what} at rtol ${rtol}: twins ${twins.toExponential(2)} RT apart, ${off.toExponential(2)} RT from the run at rtol 1e-10`);
    }
  }
});

test('a chain of calls keeps the stable form: 100 calls to 10 ns at rtol 1e-8, twins agree and each is within its promise of a tighter run', () => {
  // (2.0/review-dec3b's F3: the form was a local of each call, so every call of a chain re-entered on the
  // ordinary rows and took them to their rounding before its first stall: 100 retries in 100 calls, twins
  // 3.55e-7 RT apart and as far from the rtol 1e-9 run, 3.2× the promise of (rtol + atol) RT = 1.1e-7 RT,
  // ok and unwarned, where one call to 10 ns is 1.08e-9. Carried in state.history: 1.09e-9, one retry)
  const { dV, dev, rest } = cell8();
  const VT = (GAS_CONSTANT * 300) / FARADAY, apart = (a, b) => Math.max(...a.phi.map((p, i) => Math.abs(p - b.phi[i]) / VT));
  const chains = [0, 1].map((seed) => {
    let s = 12345 + seed;
    const rnd = () => { s = (s * 1103515245 + 12345) % 2147483648; return s / 2147483648 - 0.5; };
    let r = { state: seed === 0 ? rest.state : { ...rest.state, uLo: Float64Array.from(rest.state.uLo, (v) => v + 1e-16 * rnd()) } }, retries = 0;
    for (let k = 1; k <= 100; k++) {
      r = dev.advance({ from: k === 1 ? r.state : r, V: { right: dV }, to: k * 1e-10, rtol: 1e-8 });
      assert.ok(r.ok, `call ${k}: ${r.reason}`);
      retries += r.diagnostics.gaussRetries ?? 0;
      // (each call after the first comes in in the form, by its history)
      if (k > 1) assert.ok(r.diagnostics.gaussFirst >= 1, `call ${k}: ${JSON.stringify({ first: r.diagnostics.gaussFirst, retries: r.diagnostics.gaussRetries })}`);
    }
    assert.ok(retries <= 2, `${retries} retries in 100 calls`);
    return r;
  });
  const reference = dev.advance({ from: rest.state, V: { right: dV }, by: 1e-8, rtol: 1e-9 });
  assert.ok(reference.ok, reference.reason);
  const twins = apart(chains[0], chains[1]), off = Math.max(...chains.map((c) => apart(c, reference)));
  // (a tenth of the promise, 1.1e-8 RT, for each)
  assert.ok(twins < 1.1e-8 && off < 1.1e-8, `twins ${twins.toExponential(2)} RT apart, ${off.toExponential(2)} RT from the tighter run`);
});

test('a carried state keeps the stable form: twins of a state past its jump, carried by an edit or a regrid, stay together and within the promise', () => {
  // (carry() drops a state's BDF2 history, rule 4, and with it took the form its steps were in: the next
  // steps began on the ordinary rows and took them to their rounding, the 4e-7–4e-6 RT the form exists for.
  // A state 10 ps after the jump, five twins 1e-16 RT apart in the low words, carried and advanced to 20 ps
  // at rtol 1e-8: by an edit of OH⁻'s D, 1.5e-5 RT apart and 2.9e-5 RT from the rtol 1e-10 run; by a regrid,
  // 7.5e-6 and 1.05e-5; 95–260× the promise of (rtol + atol) RT = 1.1e-7 RT, ok and silent. The carried
  // starts themselves were within 2e-15 RT of each other: carry's projection, absolute, didn't part them.
  // Kept (carry.js, rule 4): 0 and 8.6e-15 apart, 8e-12 RT from it. 2.0/advance-silences)
  const { dV, dev, rest } = cell8();
  const VT = (GAS_CONSTANT * 300) / FARADAY, apart = (a, b) => Math.max(...a.phi.map((p, i) => Math.abs(p - b.phi[i]) / VT));
  const mid = dev.advance({ from: rest, V: { right: dV }, to: 1e-11, rtol: 1e-10 });
  assert.ok(mid.ok && mid.state.history?.gaussFirst, mid.reason);
  const starts = [0, 1, 2, 3, 4].map((seed) => {
    let s = 12345 + seed;
    const rnd = () => { s = (s * 1103515245 + 12345) % 2147483648; return s / 2147483648 - 0.5; };
    return seed === 0 ? mid.state : { ...mid.state, uLo: Float64Array.from(mid.state.uLo, (v) => v + 1e-16 * rnd()) };
  });
  for (const [what, target] of [['an edit of a D', dev.edit({ 'materials/water/species/OH-/D': 5.274e-9 })], ['a regrid', dev.regrid({ hmin: 1e-9, hmax: 3.9e-5, ratio: 1.5 })]]) {
    const carried = starts.map((s) => {
      const c = target.carry(s);
      assert.ok(c.ok, c.reason);
      assert.equal(c.state.history?.gaussFirst, true, `${what}: the carried state keeps the form`);
      return c.state;
    });
    const leg = (from, rtol) => target.advance({ from, V: { right: dV }, to: 2e-11, rtol });
    const reference = leg(carried[0], 1e-10);
    assert.ok(reference.ok, `${what}, the reference: ${reference.reason}`);
    const runs = carried.map((from) => leg(from, 1e-8));
    let twins = 0, off = 0;
    for (const a of runs) {
      assert.ok(a.ok, `${what}: ${a.reason}`);
      off = Math.max(off, apart(a, reference));
      for (const b of runs) twins = Math.max(twins, apart(a, b));
    }
    // (a tenth of the promise, 1.1e-8 RT, for each)
    assert.ok(twins < 1.1e-8 && off < 1.1e-8, `${what}: twins ${twins.toExponential(2)} RT apart, ${off.toExponential(2)} RT from the run at rtol 1e-10`);
  }
});

// five starts from a state, the low words of all but the first moved by up to 1e-16 RT
function twinsOf(state) {
  return [0, 1, 2, 3, 4].map((seed) => {
    let s = 12345 + seed;
    const rnd = () => { s = (s * 1103515245 + 12345) % 2147483648; return s / 2147483648 - 0.5; };
    return seed === 0 ? state : { ...state, uLo: Float64Array.from(state.uLo, (v) => v + 1e-16 * rnd()) };
  });
}

test('a start no step produced takes the stable form from its first step: held at rest the cell stays at its start, and twin starts agree', () => {
  // (2.0/promise-fuzz's F1: a call from a solve's state with no jump in its drive (a hold, a ramp, a
  // waveform's start) took its first step on the ordinary Gauss rows, and that step's first Newton correction
  // repaired the start's Gauss residual, a rounding (0.60 ε of its row's terms at the worst row, solve's own),
  // which moved the mode ε alone holds: held at rest, nothing driven, φ moved 6.95e-7 RT by 1 ps at rtol 1e-3,
  // 1e-6 and 1e-8 alike, 6.3× the promise of (rtol + atol) RT at 1e-8, and came back at ε/σ (6.0e-11 s); five
  // twin starts 1e-16 RT apart in the low words came out 1.3e-5 RT apart at 1 ps; ok and silent. Now its first
  // step is in the form, the start's residual carried as a jump's is: the rest is its start to the bit, in 16
  // factorizations where it took 21–136, and the twins agree to rounding. 2.0/rest-start)
  const { dV, dev, rest } = cell8();
  const VT = (GAS_CONSTANT * 300) / FARADAY, apart = (a, b) => Math.max(...a.phi.map((p, i) => Math.abs(p - b.phi[i]) / VT));
  for (const rtol of [1e-3, 1e-6, 1e-8]) {
    for (const to of [1e-12, 1e-11, 1e-10]) {
      const a = dev.advance({ from: rest, V: { right: 0 }, to, rtol });
      assert.ok(a.ok, `held to ${to} s at rtol ${rtol}: ${a.reason}`);
      // (measured 0: a ten-thousandth of the tightest promise here is 1.1e-11 RT)
      assert.ok(apart(a, rest) <= 1e-11, `held to ${to} s at rtol ${rtol}: φ moved ${apart(a, rest).toExponential(2)} RT`);
      assert.ok(a.diagnostics.gaussFirst >= 1, 'the steps take Gauss\'s stable form from the first');
    }
  }
  // and from twin starts, held and on a ramp from rest (no jump either way), each against the run at rtol 1e-10
  const starts = twinsOf(rest.state);
  const legs = {
    'held to 10 ps': (from, rtol) => dev.advance({ from, V: { right: 0 }, to: 1e-11, rtol }),
    'a ramp to dV over 10 ps': (from, rtol) => dev.advance({ from, V: { right: { t: [0, 1e-11], values: [0, dV] } }, to: 1e-11, rtol }),
  };
  for (const [what, leg] of Object.entries(legs)) {
    const reference = leg(rest.state, 1e-10);
    assert.ok(reference.ok, reference.reason);
    for (const rtol of [1e-8, 1e-6]) {
      const runs = starts.map((from) => leg(from, rtol));
      let twins = 0, off = 0;
      for (const a of runs) {
        assert.ok(a.ok, `${what} at rtol ${rtol}: ${a.reason}`);
        off = Math.max(off, apart(a, reference));
        for (const b of runs) twins = Math.max(twins, apart(a, b));
      }
      // (twins: a tenth of rtol 1e-8's promise, 1.1e-7 RT; each against the tighter run, a tenth of its own)
      assert.ok(twins < 1.1e-8 && off < 0.1 * (rtol + 1e-7), `${what} at rtol ${rtol}: twins ${twins.toExponential(2)} RT apart, ${off.toExponential(2)} RT from the run at rtol 1e-10`);
    }
  }
});

test('the cell held at rest to 10 ps at rtol 1e-8 steps: no step refused, no refusal blaming an overflowing current', () => {
  // (2.0/promise-fuzz's F2: refused, "step size underflows at t=0: a terminal current overflows", after 1,032
  // rejections and 5,097 factorizations, nothing happening in the device. The coarse step and its two half
  // steps each repaired the start's rounding (above) to their own, 1e-10 RT apart at any step size: a local
  // error ratio near 12 at rtol 1e-8 that no step shrinks. So the step halved, and its clock, which runs from
  // the call's start (tau = 0), never underflows short of a subnormal step; F·ΔQ/h overflowed first, and that
  // last rejection was the reason given. One twin start of five was refused so at 1 ps too. In the form from
  // the first step: 8 steps, none rejected.)
  const { dev, rest } = cell8();
  for (const to of [1e-12, 1e-11]) {
    for (const [k, from] of twinsOf(rest.state).entries()) {
      const a = dev.advance({ from, V: { right: 0 }, to, rtol: 1e-8 });
      assert.ok(a.ok, `twin ${k} to ${to} s: ${a.reason}`);
      assert.equal(a.diagnostics.rejected, 0, `twin ${k} to ${to} s`);
    }
  }
});

function junction39() {
  // (stress2 junction 39: a 456 mM / 1 mM boundary spread over a tenth of the length)
  const left = { 'Na+': 456.1947811469336, 'Zn2+': 0.4511588351034126, 'Cl-': 143.5375839485088, 'SO42-': 156.7797574343158 };
  const right = { 'Na+': 1.0080665773451025, 'Zn2+': 0.17889756663585832, 'Cl-': 0.5508284385839783, 'SO42-': 0.4075166360164204 };
  const L = 0.00035013889092151847, x = [0, 0.45 * L, 0.55 * L, L];
  const def = {
    T: 300, library: [water(pick('Na+', 'Zn2+', 'Cl-', 'SO42-'))],
    regions: [{ name: 'a', material: 'water', length: L, c0: Object.fromEntries(Object.keys(left).map((n) => [n, { x, values: [left[n], left[n], right[n], right[n]] }])) }],
    contacts: { left: { bath: { c: { ...left }, reference: 'Cl-' }, V: 0 }, right: { bath: { c: { ...right }, reference: 'Cl-' }, I: 0 } },
    grid: { hmin: 1e-9, hmax: 3.5e-5, ratio: 1.5 },
  };
  return compile(def);
}

// a state's history without Gauss's stable form: the steps from it start on the ordinary rows, as a chain's
// do after a call that never entered the form (the retry and Newton's floor are theirs)
const ordinaryRows = (r) => { const { gaussFirst, ...history } = r.state.history; return { ...r.state, history }; };

test('a liquid junction from its seeds, past the first nanosecond', () => {
  const dev = junction39(), a = dev.advance({ by: 1e-9 });
  checked(a);
  // (a cold start is a start no step produced: its steps take Gauss's stable form from the first, 46 steps and
  // 104 factorizations, where its first step on the ordinary rows stalled at their floor and was retried, 174)
  assert.ok(a.diagnostics.gaussFirst >= 1 && !a.diagnostics.gaussRetries, JSON.stringify(a.diagnostics, ['gaussFirst', 'gaussRetries']));
  // (the steps follow the device, not the rounding: 46 steps where the refusal had spent 6,268 factorizations)
  assert.ok(a.diagnostics.accepted < 100 && a.diagnostics.rejected < 10, JSON.stringify({ accepted: a.diagnostics.accepted, rejected: a.diagnostics.rejected }));
  // and on the ordinary rows, from the cold start's state at 1e-18 s its history saying they were its steps' rows:
  // the stall, its retry into the form (once), and the steps on in it (58 steps, 153 factorizations)
  const early = dev.advance({ to: 1e-18 });
  assert.ok(early.ok, early.reason);
  const b = dev.advance({ from: ordinaryRows(early), to: 1e-9 });
  checked(b);
  assert.ok(b.diagnostics.gaussRetries >= 1 && b.diagnostics.accepted < 100 && b.diagnostics.rejected < 10, JSON.stringify(b.diagnostics, ['accepted', 'rejected', 'gaussRetries']));
});

test('a junction ramp that misses Gauss’s first form recovers after rejection or warns on fallback', () => {
  const dev = junction39(), from = dev.advance({ by: 1e-9 });
  assert.ok(from.ok, from.reason);
  assert.ok(from.state.history?.gaussFirst, 'the initial transient enters the first form');

  // The only held voltage sets the gauge. Ramping it by 250 mV translates each φ and the floating
  // right terminal by that voltage, leaving ion concentrations unchanged at the same time.
  const by = 4e-9, dV = 0.25;
  const V = { left: ramp({ from: 0, to: dV, start: from.state.time, duration: 2e-9 }) };
  const unshifted = dev.advance({ from, by });
  assert.ok(unshifted.ok, unshifted.reason);

  const recovered = dev.advance({ from, by, V, numerics: { initialStep: 0.75e-9 } });
  assert.ok(recovered.ok, recovered.reason);
  assert.ok(recovered.diagnostics.gaussFirstMisses >= 1);
  assert.ok(recovered.diagnostics.rejected >= recovered.diagnostics.gaussFirstMisses);
  assert.equal(recovered.diagnostics.gaussFirstFallbacks ?? 0, 0);
  assert.equal(recovered.warnings.some((w) => w.code === 'advance.gauss-fallback'), false);

  const fallback = dev.advance({ from, by, V, numerics: { initialStep: 1.5e-9 } });
  assert.ok(fallback.ok, fallback.reason);
  assert.ok(fallback.diagnostics.gaussFirstMisses >= 1);
  assert.ok(fallback.diagnostics.gaussFirstFallbacks >= 1);
  const warned = fallback.warnings.filter((w) => w.code === 'advance.gauss-fallback');
  assert.deepEqual(warned.map((w) => w.steps), [fallback.diagnostics.gaussFirstFallbacks]);

  for (const r of [recovered, fallback]) {
    assert.ok(Math.abs(r.terminals.right.V - unshifted.terminals.right.V - dV) < 3e-7);
    for (const [i, phi] of unshifted.phi.entries()) assert.ok(Math.abs(r.phi[i] - phi - dV) < 3e-7);
    for (const [name, c] of Object.entries(unshifted.c)) {
      for (const [i, amount] of c.entries()) assert.ok(Math.abs(r.c[name][i] / amount - 1) < 1e-9);
    }
  }

  const fixed = dev.advance({ from, by, V, step: 1.5e-9 });
  assert.equal(fixed.ok, false);
  assert.match(fixed.reason, /the step ending at t=.*Newton .*φ.*left end of region 'a'/);
  assert.equal(fixed.diagnostics.gaussFirstFallbacks, 1);
  assert.equal(fixed.diagnostics.accepted, 0);
});

test('a sharp liquid junction whose rounding failed the storage audit, not Newton', () => {
  // (stress2 junction 18: K+ 0.027 mM against 684 mM across a sharp boundary; every converged step from
  // 9.5e-20 s down to 7e-28 s failed a species cut's audit by ~1.2× its allowance, the field's rounding
  // moving a flux of 8e-26 mol/m² a step past 1e-8 of itself)
  const left = { 'K+': 0.026663502129836616, 'Zn2+': 33.16272192857738, 'NO3-': 35.27483167251197, 'Cl-': 31.07727568677263 };
  const right = { 'K+': 684.0823310531177, 'Zn2+': 29.67847055647269, 'NO3-': 509.74282014115687, 'Cl-': 233.6964520249063 };
  const half = 0.00022354101850776916;
  const def = {
    T: 300, library: [water(pick('K+', 'Zn2+', 'NO3-', 'Cl-'))],
    regions: [{ name: 'a', material: 'water', length: half, c0: { ...left } }, { name: 'b', material: 'water', length: half, c0: { ...right } }],
    contacts: { left: { bath: { c: { ...left }, reference: 'NO3-' }, V: 0 }, right: { bath: { c: { ...right }, reference: 'NO3-' }, I: 0 } },
    grid: { hmin: 3.22e-10, hmax: 4e-5, ratio: 1.2 },
  };
  const dev = compile(def), a = dev.advance({ by: 1e-9 });
  checked(a);
  // (one retry, then the stable form first at every step: 441 steps, 1,973 factorizations; retried at
  // each step instead, 24 iterations before each, 432 retries, 43 rejections and 15,263. A cold start now takes
  // the form from its first step: 441 steps, 1,380 factorizations, no retry; 2.0/rest-start. On 4bd3909, before
  // that, its one retry was Newton's, not the storage audit's this test was named for)
  const d = a.diagnostics;
  assert.ok(d.gaussFirst >= 1 && !d.gaussRetries && d.rejected === 0 && d.factorizations < 4000, JSON.stringify(d, ['accepted', 'rejected', 'gaussRetries', 'gaussFirst', 'factorizations']));
  // and on the ordinary rows, from the cold start's state at 1e-18 s: a retry, then the form (439 steps, 1,370)
  const early = dev.advance({ to: 1e-18 });
  assert.ok(early.ok, early.reason);
  const b = dev.advance({ from: ordinaryRows(early), to: 1e-9 });
  checked(b);
  const e = b.diagnostics;
  assert.ok(e.gaussRetries >= 1 && e.gaussRetries <= 3 && e.rejected === 0 && e.factorizations < 4000, JSON.stringify(e, ['accepted', 'rejected', 'gaussRetries', 'gaussFirst', 'factorizations']));
});
