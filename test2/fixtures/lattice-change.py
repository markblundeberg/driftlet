# A lattice store's change between two states at 60 digits (mpmath), for port-surface.test.js:
# amount = measure·c_max·w_a/(1 + Σw), w_b = (c_ref,b/c_max)·e^{ζ_b}, the inputs rotated to start at
# species a's own ζ (statistics.js statStore). Cases: one to three species, half full to a bare
# fraction of 1e-12, steps from 1e-6 to 3 RT, the species moving together or apart.
# Run: python3 test2/fixtures/lattice-change.py > test2/fixtures/lattice-change.json
import json
import mpmath as mp
mp.mp.dps = 60

def amount(p, x):
    meas, a, m, cmax = mp.mpf(p[0]), int(p[1]), int(p[3]), mp.mpf(p[4])
    cref = [mp.mpf(v) for v in p[5:5 + m]]
    z = [0] * m
    for q in range(m):
        z[(a + q) % m] = mp.mpf(x[q])
    w = [cref[b] / cmax * mp.e ** z[b] for b in range(m)]
    return meas * cmax * w[a] / (1 + sum(w))

cases = []
def add(label, m, a, zeta, dx, cref=None):
    cmax = 1e-6
    p = [2.5e-3, a, 3, m, cmax] + (cref or [cmax] * m)
    x0 = [zeta[(a + q) % m] for q in range(m)]
    change = amount(p, [x0[q] + dx[q] for q in range(m)]) - amount(p, x0)
    cases.append({'label': label, 'p': p, 'x0': x0, 'dx': dx, 'change': float(change)})

add('one species, half full, a small step', 1, 0, [0.0], [1e-6])
add('one species, bare 1e-12, 0.1 RT', 1, 0, [27.631], [0.1])
add('one species, bare 1e-12, 3 RT down', 1, 0, [27.631], [-3.0])
add('two, O ≈ 1 − 1e-9, R ~ 1e-5, a step of the couple', 2, 0, [20.7, 9.2], [-0.05, 0.05])
add('two, the same, read from R', 2, 1, [20.7, 9.2], [0.05, -0.05])
add('two, the common mode alone, bare 1e-9', 2, 0, [20.7, 20.0], [0.3, 0.3])
add('two, bare 1e-3, 1 RT apart', 2, 1, [6.9, 3.0], [1.0, -1.0])
add('three, c_ref unequal, mixed steps', 3, 2, [5.0, -2.0, 8.0], [0.2, -0.7, 1e-4], [1e-6, 3e-7, 1e-6])
add('three, nearly empty, 2 RT up', 3, 0, [-20.0, -18.0, -25.0], [2.0, 2.0, 2.0])
print(json.dumps(cases, indent=1))
