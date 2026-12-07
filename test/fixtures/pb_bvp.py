"""Poisson–Boltzmann in x (scipy solve_bvp), a neutral multi-ion bulk beside a plane at drop s: the
layer's charge q (Gauss: −ε ψ'(0)) and each ion's excess ∫(c_i(x) − c_i)dx, by quadrature of the
solved profile. Independent of the first integral. JSON per case."""
import json, numpy as np
from scipy.integrate import solve_bvp, quad
F, R = 96485.33212331001, 8.314462618153241
EPS0 = 8.8541878188e-12
def case(c, z, s, T=298.15, epsr=78.3):
    c, z = np.array(c, float), np.array(z, float)
    assert abs((c * z).sum()) < 1e-9 * c.sum()
    eps = epsr * EPS0; VT = R * T / F
    lam = np.sqrt(eps * R * T / (F**2 * (c * z * z).sum()))
    Lx = 40 * lam * max(1, abs(s))
    # u = φ/V_T relative to bulk; u'' = −(F²/(εRT)) Σ z c e^{−z u}... in x scaled by λ: u'' = −Σ z c e^{−zu}/Σ z²c
    k = (c * z * z).sum()
    f = lambda x, y: np.vstack([y[1], -(z[:, None] * c[:, None] * np.exp(-z[:, None] * y[0][None, :])).sum(0) / k])
    bc = lambda ya, yb: np.array([ya[0] - s, yb[0]])
    X = np.linspace(0, Lx / lam, 4000)
    y0 = np.vstack([s * np.exp(-X), -s * np.exp(-X)])
    sol = solve_bvp(f, bc, X, y0, tol=1e-10, max_nodes=1000000)
    assert sol.success, sol.message
    # charge in the solution: −ε dψ/dx at the plane (outward from the solution) = ε (V_T/λ) u'(0)
    q = eps * VT / lam * sol.sol(0)[1]
    gam = [ci * lam * quad(lambda x: np.expm1(-zi * sol.sol(x)[0]), 0, Lx / lam, limit=500, epsabs=0, epsrel=1e-11)[0] for ci, zi in zip(c, z)]
    return {'c': list(c), 'z': list(z), 's': s, 'T': T, 'epsr': epsr, 'q': q, 'gam': gam}
out = []
for c, z, s in [([100, 50], [-1, 2], 2.0), ([100, 50], [-1, 2], -3.0), ([100, 100], [-1, 1], 4.0)]:
    out.append(case(c, z, s))
# HH's outside bath at 6.3 °C
VT = R * 279.45 / F
na, k, cl = 50 * np.exp(0.05 / VT), 400 * np.exp(-0.077 / VT), 40 * np.exp(0.054387 / VT)
out.append(case([na, k, cl, na + k - cl], [1, 1, -1, -1], -0.03 / VT, T=279.45))
for o in out: print(json.dumps(o))
