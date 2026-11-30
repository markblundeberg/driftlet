// Where other features read a species under a statistics model (the stats review, 2.0/review-stats,
// and the expert reading, 2.0/expert-read): bulk reactions and faces' kinetics, an analytic diffuse
// layer beside a model, Debye–Hückel's range, Boltzmann's degeneracy, SG's far tail.
//
// Closed forms and references, each stated before testing:
// - Recombination in concentrations (fixtures/kinetics_fd.py, mpmath at 40 digits): at a node whose
//   carriers sit at ζ_n, ζ_p, n = N_c 𝓕_{1/2}(ζ_n), p = N_v 𝓕_{1/2}(ζ_p); radiative k n p (1 − e^{−a}),
//   Auger (C_n n + C_p p) n p (1 − e^{−a}), SRH n p (1 − e^{−a})/(τ_p(n + γ_n n₁) + τ_n(p + γ_p p₁)),
//   γ = 𝓕_{1/2}(ζ)/e^ζ (1.x's emission scaling); a = ζ_n + ζ_p + E_g/V_T. A shared lattice's A + B → C:
//   k c_A c_B (1 − e^{−a}), c_a = c_max w_a/(1 + Σw).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { semiconductor } from '../src2/data.js';
import { evaluate, workspace } from '../src2/assemble.js';
import * as P from '../src2/probe.js';
import * as S from '../src2/statistics.js'; // (a namespace: an export added here is undefined, not an import error, on older code)
import { sg } from '../src2/constitutive.js';
import { thinCell } from './electrode-fixtures.js';
import { pore } from './port-fixtures.js';
import { FARADAY as F, GAS_CONSTANT, AVOGADRO } from '../src2/constants.js';

const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
const fixture = (name) => readFileSync(new URL(`./fixtures/${name}`, import.meta.url), 'utf8').trim().split('\n').map(JSON.parse);

// Each channel's rate at a state built by hand: φ̂ = 0, each species' level set from its ζ at every
// node (ζ = η − zφ̂ − μ°/RT), no solve: the laws alone (assemble.js evaluate).
function ratesAt(m, zeta, mu0 = m.spec.materials[0].mu0) {
  const L = m.layout, u = new Float64Array(L.n);
  for (const [k, s] of L.slotOf) {
    const hit = /^eta@\d+:(\d+)$/.exec(k);
    if (hit) u[s] = zeta[+hit[1]] + (mu0?.[+hit[1]] ?? 0) / m.RT;
  }
  const ws = workspace(m);
  evaluate(m, u, new Float64Array(L.n), m.driveSample({}), ws);
  return (id) => ws.rate[L.channels.find((ch) => ch.id === id).index];
}

test('sgStat in the far tail: every model\'s flux and slopes finite where c underflows (ζ < −745), and equal to ideal SG\'s there; the excess ζ − ln(c/c_ref) from the model in the log domain, against the direct route where that is exact, and its slope against a difference', () => {
  // (2.0/review-stats finding 7: ex = ζ − ln(c/c_ref) was +∞ − ∞ once c underflowed, NaN flux)
  const models = {
    'fermi-dirac ½': [1, 1, 46.5], 'fermi-dirac 0': [2, 1, 46.5], lattice: [3, 1, 5000, 1000], 'redlich-kister': [4, 1, 3e4, 3e4, 2, -1.5, 0.4],
    'debye-huckel': [5, 2, 1e10, 7e-10, 4e-10, 1000, 1000, 1, -1],
  };
  const slope = new Float64Array(16), s0 = new Float64Array(4);
  for (const [name, M] of Object.entries(models)) {
    const m = M[1], at = (zL, zR, e, d) => S.sgStat.value([1, 0, 1, ...M], Float64Array.from([...Array(m).fill(zL), ...Array(m).fill(zR), e, d]), slope);
    for (const z of [-746, -800, -1e4]) {
      const N = at(z, z - 1, 0.5, 1.5), ideal = sg.value([1000], [z, z - 1, 0.5, 1.5], s0);
      assert.ok(N === 0 && ideal === 0, `${name} at ζ ${z}: ${N} (ideal SG ${ideal})`);
      assert.ok([...slope.slice(0, 2 * m + 2)].every(Number.isFinite), `${name} at ζ ${z}: slopes ${[...slope.slice(0, 2 * m + 2)]}`);
    }
    // one end underflowed, the other not: the flux from the live end
    const N = at(-800, -5, 793, -2);
    assert.ok(Number.isFinite(N) && N !== 0 && [...slope.slice(0, 2 * m + 2)].every(Number.isFinite), `${name}, one end at −800: ${N}`);
    // the excess against ζ − ln(c/c_ref) where c is well within range (both routes' rounding, ~|ζ|·ε),
    // and its slope against a central difference (whose rounding, ~|ζ|·ε/h, is the 1e-9)
    const dex = new Float64Array(m), dd = new Float64Array(m), c = new Float64Array(m), K = new Float64Array(m * m);
    const cref = M[0] === 3 ? M[3] : M[0] === 5 ? M[5] : M[0] === 4 ? M[3] : M[2];
    for (const z of [-40, -31, -30, -29, -5, 0, 2.5]) {
      const zs = Float64Array.from(Array(m).fill(z)), ex = S.excessOf(M, 0, zs, dex);
      S.evaluate(M, zs, c, K);
      assert.ok(Math.abs(ex - (z - Math.log(c[0] / cref))) < 1e-13 * Math.max(1, Math.abs(z)), `${name} at ζ ${z}: ex ${ex} against ${z - Math.log(c[0] / cref)}`);
      for (let b = 0; b < m; b++) {
        const up = Float64Array.from(zs), dn = Float64Array.from(zs), h = 1e-5;
        up[b] += h; dn[b] -= h;
        const fd = (S.excessOf(M, 0, up, dd) - S.excessOf(M, 0, dn, dd)) / (2 * h);
        assert.ok(Math.abs(dex[b] - fd) < 1e-8 * Math.abs(fd) + 1e-9, `${name} at ζ ${z}: ∂ex/∂ζ_${b} ${dex[b]} against ${fd}`);
      }
    }
  }
});
